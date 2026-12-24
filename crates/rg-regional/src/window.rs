//! The window: a square raster in a gnomonic projection about its centre, north up.
//!
//! In this projection every great circle is a straight line, and cells stay square to 0.5% at
//! 600 km. It doesn't know about cube faces, so a window can lie anywhere.

use rg_geo::DetMath;
use glam::DVec3;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;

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
    fn axes(&self) -> (DVec3, DVec3) {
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

    pub fn contains(&self, (x, y): (f64, f64)) -> bool {
        let last = (self.n - 1) as f64;
        (0.0..=last).contains(&x) && (0.0..=last).contains(&y)
    }

    /// Cells between node `i` and the nearest edge of the window.
    pub fn from_edge(&self, i: usize) -> usize {
        let (x, y) = (i % self.n, i / self.n);
        x.min(y).min(self.n - 1 - x).min(self.n - 1 - y)
    }

    /// The window as the kind of grid the planet's own routing works on. Node = row · n + column.
    pub fn grid(&self) -> Grid {
        let n = self.n;
        let dir: Vec<DVec3> = par_map(n * n, |i| self.dir((i % n) as f64, (i / n) as f64));
        let step = self.cell_m() / self.radius_m;
        // A gnomonic cell covers step² · cos³ of the angle from the centre.
        let weight = dir.iter().map(|d| (step * step * d.dot(self.centre).powi_det(3) / (4.0 * std::f64::consts::PI)) as f32).collect();
        let mut adj_start = Vec::with_capacity(n * n + 1);
        let mut adj = Vec::with_capacity(8 * n * n);
        adj_start.push(0);
        for i in 0..n * n {
            let (x, y) = ((i % n) as i64, (i / n) as i64);
            for (dy, dx) in [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)] {
                let (a, b) = (x + dx, y + dy);
                if a >= 0 && b >= 0 && a < n as i64 && b < n as i64 {
                    adj.push((b * n as i64 + a) as u32);
                }
            }
            adj_start.push(adj.len() as u32);
        }
        Grid {
            // The resolution a whole planet of such cells would have: river steering reads the
            // cell size from it.
            res: (std::f64::consts::FRAC_PI_2 / step).round() as u32,
            n: n * n,
            dir,
            weight,
            adj_start,
            adj,
            min_edge: (0.99 * step) as f32,
            max_edge: (step * std::f64::consts::SQRT_2) as f32,
            // Only for converting to and from cube faces, which a window doesn't have.
            sample_node: Vec::new(),
            node_sample: Vec::new(),
        }
    }
}
