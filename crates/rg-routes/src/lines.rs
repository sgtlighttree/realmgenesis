//! From steps on a grid to a line that looks travelled.

use glam::DVec3;

/// Points of a finished line are this far apart, km.
const POINT_KM: f64 = 5.0;

/// Leave out points of `path` where one can as well go straight on. `cost(p, q)`: what the
/// straight way costs, `None` = there is none. A shortcut may cost `slack` times the way it
/// replaces, and skips at most `skip` points.
pub fn pulled(path: &[DVec3], cost: impl Fn(DVec3, DVec3) -> Option<f64>, slack: f64, skip: usize) -> Vec<DVec3> {
    let steps: Vec<f64> = path.windows(2).map(|w| cost(w[0], w[1]).unwrap_or(f64::INFINITY)).collect();
    let mut out = vec![path[0]];
    let mut a = 0;
    while a + 1 < path.len() {
        // The furthest point that can be reached directly.
        let straight = |&b: &usize| cost(path[a], path[b]).is_some_and(|c| c <= slack * steps[a..b].iter().sum::<f64>());
        a = (a + 2..path.len().min(a + skip + 2)).rev().find(straight).unwrap_or(a + 1);
        out.push(path[a]);
    }
    out
}

/// A round line through all `points` (centripetal Catmull-Rom), but straight where the round one would leave the ground
/// that `may` allows.
pub fn rounded(points: &[DVec3], radius_km: f64, may: impl Fn(DVec3) -> bool) -> Vec<DVec3> {
    let n = points.len();
    let mut out = vec![points[0]];
    for k in 0..n - 1 {
        let (p, q) = (points[k], points[k + 1]);
        // Beyond the ends, the line goes on straight.
        let before = if k > 0 { points[k - 1] } else { 2.0 * p - q };
        let after = if k + 2 < n { points[k + 2] } else { 2.0 * q - p };
        let pieces = (p.distance(q) * radius_km / POINT_KM).round().max(1.0) as usize;
        let at = |i: usize| i as f64 / pieces as f64;
        let curve: Vec<DVec3> = (1..pieces).map(|i| spline(before, p, q, after, at(i)).normalize()).collect();
        if curve.iter().all(|&d| may(d)) {
            out.extend(curve);
        } else {
            out.extend((1..pieces).map(|i| p.lerp(q, at(i)).normalize()));
        }
        out.push(q);
    }
    out
}

/// Centripetal Catmull-Rom between `p` and `q`: no loops, whatever the spacing.
fn spline(o: DVec3, p: DVec3, q: DVec3, r: DVec3, t: f64) -> DVec3 {
    let gap = |a: DVec3, b: DVec3| a.distance(b).sqrt().max(1e-9);
    let (t0, t1) = (-gap(o, p), 0.0);
    let t2 = gap(p, q);
    let t3 = t2 + gap(q, r);
    let t = t * t2;
    let mix = |a: DVec3, b: DVec3, ta: f64, tb: f64| (a * (tb - t) + b * (t - ta)) / (tb - ta);
    let (a, b, c) = (mix(o, p, t0, t1), mix(p, q, t1, t2), mix(q, r, t2, t3));
    let (d, e) = (mix(a, b, t0, t2), mix(b, c, t1, t3));
    mix(d, e, t1, t2)
}

pub fn length_km(line: &[DVec3], radius_km: f64) -> f64 {
    line.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>() * radius_km
}
