//! A drawn line on the globe: how far a place is from it, on which side, and how far along.

use glam::DVec3;

pub struct Line {
    points: Vec<DVec3>,
    /// How far along the line each point lies, m.
    at_m: Vec<f64>,
    radius_m: f64,
    /// A cap that holds the line: its middle, and its radius as a chord on the unit sphere.
    middle: DVec3,
    reach: f64,
}

/// Where a place lies relative to a line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spot {
    pub distance_m: f64,
    /// How far to the left of the line, m; negative on its right. Beyond an end, measured from the
    /// line carried on straight, so nothing jumps there.
    pub side_m: f64,
    /// How far along the nearest point of the line is, m.
    pub along_m: f64,
}

/// Longer pieces are split, so that a straight chord stays close to the ground.
const LONGEST_M: f64 = 60_000.0;

impl Line {
    /// Points closer together than `finest_m` are thinned out.
    pub fn new(path: &[DVec3], radius_m: f64, finest_m: f64) -> Self {
        let mut points: Vec<DVec3> = Vec::new();
        for (k, &p) in path.iter().enumerate() {
            let p = p.normalize();
            let Some(&last) = points.last() else {
                points.push(p);
                continue;
            };
            let far = (p - last).length() * radius_m;
            // The end always counts.
            if far < 1.0 || (far < finest_m && k + 1 < path.len()) {
                continue;
            }
            let parts = (far / LONGEST_M).ceil() as usize;
            points.extend((1..parts).map(|i| last.lerp(p, i as f64 / parts as f64).normalize_or(last)));
            points.push(p);
        }
        let mut at_m = vec![0.0];
        for w in points.windows(2) {
            at_m.push(at_m[at_m.len() - 1] + (w[1] - w[0]).length() * radius_m);
        }
        let middle = points.iter().sum::<DVec3>().normalize_or(points[0]);
        let reach = points.iter().map(|p| (*p - middle).length()).fold(0.0, f64::max);
        Self { points, at_m, radius_m, middle, reach }
    }

    pub fn length_m(&self) -> f64 {
        self.at_m[self.at_m.len() - 1]
    }

    pub fn points(&self) -> &[DVec3] {
        &self.points
    }

    /// Could `d` be within `far_m` of the line? Quick, and never wrong with a no.
    pub fn may_reach(&self, d: DVec3, far_m: f64) -> bool {
        (d - self.middle).length() <= self.reach + far_m / self.radius_m
    }

    /// The nearest place on the line, if it is within `far_m`.
    pub fn spot(&self, d: DVec3, far_m: f64) -> Option<Spot> {
        if !self.may_reach(d, far_m) {
            return None;
        }
        let far = far_m / self.radius_m;
        let mut best = (far * far, None);
        for k in 0..self.points.len().max(2) - 1 {
            let a = self.points[k];
            let b = *self.points.get(k + 1).unwrap_or(&a);
            let ab = b - a;
            let long = ab.length_squared();
            let t = if long > 0.0 { ((d - a).dot(ab) / long).clamp(0.0, 1.0) } else { 0.0 };
            let off = (d - (a + ab * t)).length_squared();
            if off <= best.0 {
                best = (off, Some((k, t)));
            }
        }
        let (k, t) = best.1?;
        let distance_m = best.0.sqrt() * self.radius_m;
        let (Some(&next), Some(&b)) = (self.at_m.get(k + 1), self.points.get(k + 1)) else {
            return Some(Spot { distance_m, side_m: distance_m, along_m: 0.0 }); // a single place
        };
        let left = self.points[k].cross(b).normalize_or_zero();
        Some(Spot { distance_m, side_m: d.dot(left) * self.radius_m, along_m: self.at_m[k] + (next - self.at_m[k]) * t })
    }

    /// The place `along_m` metres from its beginning.
    pub fn at(&self, along_m: f64) -> DVec3 {
        let k = self.at_m.partition_point(|&m| m <= along_m).clamp(1, self.at_m.len().max(2) - 1);
        let (Some(&b), a) = (self.points.get(k), self.points[k - 1]) else { return self.points[0] };
        let t = ((along_m - self.at_m[k - 1]) / (self.at_m[k] - self.at_m[k - 1])).clamp(0.0, 1.0);
        a.lerp(b, t).normalize_or(a)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mask::dir_of;

    #[test]
    fn places_lie_where_they_should() {
        let r = 6.371e6;
        let line = Line::new(&[dir_of(0.0, 0.0), dir_of(0.0, 10.0)], r, 1000.0);
        let degree = r * std::f64::consts::PI / 180.0;
        assert!((line.length_m() / (10.0 * degree) - 1.0).abs() < 1e-3);
        let s = line.spot(dir_of(1.0, 4.0), 500e3).unwrap();
        assert!((s.side_m / degree - 1.0).abs() < 1e-2 && (s.along_m / (4.0 * degree) - 1.0).abs() < 1e-2, "{s:?}");
        assert!(line.spot(dir_of(-1.0, 4.0), 500e3).unwrap().side_m < 0.0, "south of a line to the east is its right");
        assert!(line.spot(dir_of(9.0, 4.0), 500e3).is_none());
        assert!((line.at(3.0 * degree) - dir_of(0.0, 3.0)).length() * r < 200.0);
        // Beyond the end, both sides meet without a jump.
        let (a, b) = (line.spot(dir_of(0.01, 12.0), 500e3).unwrap(), line.spot(dir_of(-0.01, 12.0), 500e3).unwrap());
        assert!((a.side_m - b.side_m).abs() < 3000.0 && a.distance_m > 1.9 * degree, "{a:?} {b:?}");
        // A single place.
        let dot = Line::new(&[dir_of(0.0, 0.0)], r, 1000.0);
        assert!((dot.spot(dir_of(1.0, 0.0), 200e3).unwrap().distance_m / degree - 1.0).abs() < 1e-3);
        assert_eq!(dot.at(5.0), dir_of(0.0, 0.0));
    }
}
