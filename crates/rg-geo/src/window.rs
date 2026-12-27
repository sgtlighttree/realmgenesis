//! A square raster anywhere on the planet, in a gnomonic projection about its centre, north up:
//! where regional bakes (`rg-regional`) and close-ups live.
//!
//! In this projection every great circle is a straight line, and cells stay square to 0.5% at
//! 600 km. It doesn't know about cube faces, so a window can lie anywhere.

use crate::DetMath;
use glam::DVec3;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Window {
    /// Unit direction of the centre.
    pub centre: DVec3,
    /// Distance from the first to the last sample along one side, m.
    pub size_m: f64,
    /// Samples per side.
    pub n: usize,
    pub radius_m: f64,
}

impl Window {
    pub fn new(lat_deg: f64, lon_deg: f64, size_m: f64, n: usize, radius_m: f64) -> Self {
        assert!(n >= 16 && size_m > 0.0 && size_m < radius_m, "a window needs at least 16 samples a side and must be smaller than the planet's radius");
        let ((slat, clat), (slon, clon)) = (lat_deg.to_radians().sin_cos_det(), lon_deg.to_radians().sin_cos_det());
        Self { centre: DVec3::new(clat * clon, clat * slon, slat), size_m, n, radius_m }
    }

    pub fn cell_m(&self) -> f64 {
        self.size_m / (self.n - 1) as f64
    }

    /// East and north at the centre. Exactly at a pole any direction serves as east.
    pub fn axes(&self) -> (DVec3, DVec3) {
        let east = DVec3::Z.cross(self.centre);
        let east = if east.length() > 1e-9 { east.normalize() } else { DVec3::X };
        (east, self.centre.cross(east))
    }

    /// Direction of the point (x east, y south) in cells; (0, 0) is the north-west corner.
    pub fn dir(&self, x: f64, y: f64) -> DVec3 {
        let (east, north) = self.axes();
        let half = 0.5 * (self.n - 1) as f64;
        let step = self.cell_m() / self.radius_m;
        (self.centre + east * ((x - half) * step) + north * ((half - y) * step)).normalize()
    }

    /// The inverse of [`Window::dir`], also outside the window. None on the far side of the planet.
    pub fn place(&self, dir: DVec3) -> Option<(f64, f64)> {
        let (east, north) = self.axes();
        let ahead = dir.dot(self.centre);
        let half = 0.5 * (self.n - 1) as f64;
        let step = self.cell_m() / self.radius_m;
        (ahead > 0.1).then(|| (dir.dot(east) / ahead / step + half, half - dir.dot(north) / ahead / step))
    }

    /// How far outside a direction lies, m on the window's plane; 0 inside, infinite on the other
    /// half of the planet.
    pub fn distance_m(&self, dir: DVec3) -> f64 {
        let Some((x, y)) = self.place(dir) else { return f64::INFINITY };
        let last = (self.n - 1) as f64;
        let out = |v: f64| (-v).max(v - last).max(0.0);
        out(x).hypot_det(out(y)) * self.cell_m()
    }

    pub fn contains(&self, (x, y): (f64, f64)) -> bool {
        let last = (self.n - 1) as f64;
        (0.0..=last).contains(&x) && (0.0..=last).contains(&y)
    }

    /// Cells between node `i` and the nearest edge of the window.
    pub fn from_edge(&self, i: usize) -> usize {
        let (x, y) = (i % self.n, i / self.n);
        x.min(y).min(self.n - 1 - x).min(self.n - 1 - y)
    }
}

/// Towards its edge a window fades into the planet, over at most this share of its size.
pub const FADES: f64 = 0.125;

/// Which of several windows shows at a place, and which one shows through it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layered {
    pub top: usize,
    /// The one below it, and how much of the picture is the top one's, 0..1.
    pub under: Option<(usize, f64)>,
}

impl Layered {
    /// The one that more of the picture is from.
    pub fn main(&self) -> usize {
        self.under.filter(|u| u.1 < 0.5).map_or(self.top, |u| u.0)
    }
}

/// Finer windows lie over coarser ones. Where the top one fades into the planet, the other takes over.
/// `planet.wgsl` has the same in `layered`.
pub fn layered<'a>(windows: impl Iterator<Item = &'a Window>, dir: DVec3) -> Option<Layered> {
    // From where to where one comes in.
    const FROM: f64 = FADES - 0.015;
    const FULL: f64 = FADES + 0.015;
    // Its place among the others, its number, the distance to its edge as a share of its size, and
    // which lies on top (the higher one).
    let mut two: [Option<(f64, usize, f64, f64)>; 2] = [None; 2];
    for (k, w) in windows.enumerate() {
        let Some((x, y)) = w.place(dir).filter(|&at| w.contains(at)) else { continue };
        let last = (w.n - 1) as f64;
        let edge = x.min(y).min(last - x).min(last - y) / last;
        let layer = 2.0 - w.cell_m() * 1.0e-4 - k as f64 * 1.0e-4;
        let rank = if edge >= FROM { layer } else { edge };
        if two[0].is_none_or(|t| rank > t.0) {
            two = [Some((rank, k, edge, layer)), two[0]];
        } else if two[1].is_none_or(|t| rank > t.0) {
            two[1] = Some((rank, k, edge, layer));
        }
    }
    if let [Some(a), Some(b)] = two && b.3 > a.3 {
        two = [Some(b), Some(a)];
    }
    let (_, top, edge, _) = two[0]?;
    let under = two[1].map(|(_, k, other, _)| {
        let step = |from: f64, to: f64, x: f64| {
            let t = ((x - from) / (to - from)).clamp(0.0, 1.0);
            t * t * (3.0 - 2.0 * t)
        };
        // All of it where it has its detail; else whichever has more room to its edge.
        let share = step(FROM, FULL, edge).max(1.0 - step(-0.015, 0.015, other - edge));
        (k, share)
    });
    Some(Layered { top, under: under.filter(|u| u.1 < 1.0) })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_window_passes_into_the_next() {
        let at = |lon: f64, km: f64| Window::new(0.0, lon, km * 1000.0, 1024, 6_371_000.0);
        let km = 360.0 / (std::f64::consts::TAU * 6371.0);
        // Three quarters of its size apart, and a coarser one below them.
        let all = [at(0.0, 150.0), at(112.5 * km, 150.0), at(0.0, 600.0)];
        let dir = |east_km: f64| {
            let a = east_km / 6371.0;
            DVec3::new(a.cos_det(), a.sin_det(), 0.0)
        };
        // How much of each one shows.
        let shares = |windows: &[Window], east_km: f64| {
            let mut out = vec![0.0; windows.len()];
            if let Some(l) = layered(windows.iter(), dir(east_km)) {
                let (under, share) = l.under.unwrap_or((l.top, 1.0));
                out[under] += 1.0 - share;
                out[l.top] += share;
            }
            out
        };
        assert_eq!(shares(&all[..2], 0.0), [1.0, 0.0]);
        assert_eq!(shares(&all[..2], 112.0), [0.0, 1.0]);
        assert_eq!(shares(&all[..2], 230.0), [0.0, 0.0]);
        assert!((shares(&all[..2], 56.25)[0] - 0.5).abs() < 0.05);
        assert_eq!(shares(&all, 0.0), [1.0, 0.0, 0.0]);
        assert_eq!(shares(&all, -74.0), [0.0, 0.0, 1.0]);
        for windows in [&all[..2], &all[..]] {
            for k in -2900..2900 {
                let (a, b) = (shares(windows, 0.1 * k as f64), shares(windows, 0.1 * (k + 1) as f64));
                let step = a.iter().zip(&b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
                assert!(step < 0.1 || a.iter().sum::<f64>() == 0.0 || b.iter().sum::<f64>() == 0.0, "{a:?} {b:?} at {k}");
            }
        }
    }
}
