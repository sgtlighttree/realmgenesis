//! A flat piece of ground around a place, for things a few kilometres wide.

use glam::{DVec2, DVec3};
use rg_geo::TileId;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    /// Unit vectors: the middle, and east and north there.
    pub up: DVec3,
    pub east: DVec3,
    pub north: DVec3,
    pub radius_m: f64,
}

impl Frame {
    pub fn new(middle: DVec3, radius_m: f64) -> Self {
        let up = middle.normalize();
        let east = DVec3::new(-up.y, up.x, 0.0).try_normalize().unwrap_or(DVec3::Y);
        Self { up, east, north: up.cross(east), radius_m }
    }

    pub fn of_tile(tile: TileId, radius_m: f64) -> Self {
        let (u0, v0, u1, v1) = tile.uv_bounds();
        Self::new(tile.face.uv_to_dir(0.5 * (u0 + u1), 0.5 * (v0 + v1)), radius_m)
    }

    /// Metres east and north on the plane that touches the planet in the middle → direction.
    /// The renderer does the same: `normalize(up * radius + east * x + north * y)`.
    pub fn dir(&self, at: DVec2) -> DVec3 {
        (self.up * self.radius_m + self.east * at.x + self.north * at.y).normalize()
    }

    /// The other way; only for directions on this side of the planet.
    pub fn at(&self, d: DVec3) -> DVec2 {
        let p = d * (self.radius_m / d.dot(self.up));
        DVec2::new(p.dot(self.east), p.dot(self.north))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn there_and_back() {
        let f = Frame::new(DVec3::new(0.3, -0.5, 0.7), 6.371e6);
        let p = DVec2::new(1234.0, -876.0);
        assert!(f.at(f.dir(p)).distance(p) < 1e-6);
        assert!(f.dir(DVec2::new(0.0, 100.0)).z > f.up.z && f.north.distance(f.up.cross(f.east)) < 1e-12);
    }
}
