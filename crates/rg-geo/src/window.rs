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
