//! The displayed terrain surface and its render tiles (R2, `docs/design/raster-renderer.md`).
//!
//! The surface is the committed macro height field, smoothly interpolated: a Catmull-Rom
//! bicubic through the samples (s02: bilinear facets showed at high relief). The coastline runs
//! between the cells' centres, see `coast.rs`. Lighting detail comes from the baked gradient
//! (`gradient.rs`). Sharper detail is the job of regional bakes (R4), not of this crate.
//!
//! History: until s03 this crate also streamed procedural detail (hills, gully filter, then
//! the drained detail network). It drew artifacts from orbit and stalled the UI, and was
//! removed after Matt signed off on R2; see git history before the s03 removal commit.

mod coast;
pub mod gradient;
mod patch;
pub mod tile;

pub use coast::{is_land, lake_share};
pub use patch::{is_near, Patch};
pub use tile::{tile_indices, TileData, TileGenerator, TILE_CELLS};

use glam::DVec3;
use rg_geo::CubeField;
use std::sync::Arc;

/// Samples the displayed surface. Cheap to clone (the field is shared) and `Send`, so tiles
/// and bakes can run on worker threads.
#[derive(Clone)]
pub struct TerrainSampler {
    pub macro_h: Arc<CubeField<f32>>,
    pub radius_m: f64,
    /// Windows with finer heights. Where they overlap, see [`rg_geo::layered`].
    pub patches: Arc<Vec<Patch>>,
}

impl TerrainSampler {
    pub fn new(macro_h: Arc<CubeField<f32>>, radius_m: f64) -> Self {
        Self { macro_h, radius_m, patches: Arc::default() }
    }

    /// The same planet without its patches.
    pub fn bare(&self) -> Self {
        Self::new(self.macro_h.clone(), self.radius_m)
    }

    /// Height of the displayed surface at a unit direction, metres above sea level: in a patch its
    /// own, as fine as it has them.
    pub fn macro_height(&self, dir: DVec3) -> f64 {
        self.height_at(dir, 0.0)
    }

    /// The same for a picture whose samples lie `cell_m` apart.
    pub fn height_at(&self, dir: DVec3, cell_m: f64) -> f64 {
        let planet = || self.planet_height(dir);
        let Some(at) = rg_geo::layered(self.patches.iter().map(|p| &p.window), dir) else { return planet() };
        let own = |k: usize| self.patches[k].height(dir, cell_m, planet).unwrap_or_else(planet);
        match at.under {
            Some((k, share)) => own(at.top) * share + own(k) * (1.0 - share),
            None => own(at.top),
        }
    }

    /// The planet's own surface: bicubic, brought to 0 at the coast (`coast.rs`).
    fn planet_height(&self, dir: DVec3) -> f64 {
        /// The ground reaches its own height at this share of land from the coast, or sooner: at the
        /// cells' centres it has it.
        const RISE: f64 = 0.15;
        let shore = coast::shore(&self.macro_h, dir);
        // The floor of the sea doesn't know how high the land is: a mountain at the coast had the curve
        // swing below its cells, and there was a row of pits, one to a cell, off every steep coast.
        let smooth = if shore.land > 0.0 { self.macro_h.sample_smooth(dir) } else { self.macro_h.sample_smooth_of(dir, |h| h.min(0.0)) };
        let own = |m: f64| if shore.land > 0.0 { m.max(shore.least_m) } else { m.min(shore.least_m) };
        let height = own(smooth) + (own(shore.own_m) - own(smooth)) * shore.near_coast;
        let rise = (shore.land.abs() / shore.at_centres.min(RISE)).min(1.0);
        if shore.land > 0.0 { (height * rise).max(1e-3) } else { (height * rise).min(-1e-3) }
    }

    /// Where the planet's coast is: above 0 on land, below at sea, at most 0.5 either way, and even
    /// enough in between to be read from a picture.
    pub fn land_share(&self, dir: DVec3) -> f64 {
        coast::shore(&self.macro_h, dir).land
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rg_geo::{CubeFace, DetMath};

    #[test]
    fn no_pits_off_a_steep_coast() {
        // Mountains straight from a shelf that is 60 m deep everywhere, on a slanted coast.
        let f = Arc::new(CubeField::from_fn(64, |d| if d.y + 0.4 * d.z > 0.013 { 2500.0f32 } else { -60.0 }));
        let s = TerrainSampler::new(f, 6_371_000.0);
        let (mut sea, mut deepest) = (0, 0.0f64);
        for k in 0..40_000 {
            let (y, z) = ((k % 200) as f64 * 0.001 - 0.15, (k / 200) as f64 * 0.002 - 0.2);
            let h = s.macro_height(DVec3::new(1.0, y, z).normalize());
            if h <= 0.0 {
                sea += 1;
                deepest = deepest.min(h);
            }
        }
        assert!(sea > 10_000);
        // The curve may swing a little by itself.
        assert!(deepest > -75.0, "{deepest} m");
    }

    #[test]
    fn passes_through_samples_and_keeps_the_coast() {
        let f = Arc::new(CubeField::from_fn(32, |d| ((d.x * 7.0).sin_det() * 2000.0 + d.z * 500.0) as f32));
        let s = TerrainSampler::new(f.clone(), 6_371_000.0);
        for (k, _, _, _, d) in f.iter_samples().step_by(13) {
            assert!((s.macro_height(d) - f.data[k] as f64).abs() < 1e-2);
        }
        // Between samples it is land where the coast says so.
        for i in 0..2000 {
            let t = i as f64 * 0.7311;
            let d = DVec3::new(t.sin_det(), (t * 1.3).cos_det(), (t * 0.7).sin_det()).normalize();
            assert_eq!(s.macro_height(d) > 0.0, s.land_share(d) > 0.0);
        }
    }

    /// Cells of land and sea thrown at random: the worst case for a line between them.
    fn scattered(res: u32) -> TerrainSampler {
        let hash = |d: DVec3| rg_noise::pcg3d((d.x * 4096.0).round() as i32 as u32, (d.y * 4096.0).round() as i32 as u32, (d.z * 4096.0).round() as i32 as u32).0;
        let f = CubeField::from_fn(res, |d| if hash(d).is_multiple_of(2) { 1500.0 } else { -3000.0 });
        TerrainSampler::new(Arc::new(f), 6_371_000.0)
    }

    #[test]
    fn neighbouring_cells_stay_connected() {
        let s = scattered(24);
        let f = s.macro_h.clone();
        let on = |face: CubeFace, i: f64, j: f64| face.uv_to_dir(2.0 * i / 24.0 - 1.0, 2.0 * j / 24.0 - 1.0);
        let (mut both_land, mut both_sea) = (0, 0);
        for cf in CubeFace::ALL {
            for j in 0..=24u32 {
                for i in 0..=24u32 {
                    for (di, dj) in [(1, 0), (0, 1), (1, 1)] {
                        if i + di > 24 || j + dj > 24 {
                            continue;
                        }
                        let (a, b) = (f.data[f.index(cf, i, j)] > 0.0, f.data[f.index(cf, i + di, j + dj)] > 0.0);
                        // Across a corner only the sea has to stay connected.
                        if a != b || (a && di + dj == 2) {
                            continue;
                        }
                        *(if a { &mut both_land } else { &mut both_sea }) += 1;
                        for k in 0..=40 {
                            let t = k as f64 / 40.0;
                            let d = on(cf, i as f64 + t * di as f64, j as f64 + t * dj as f64);
                            assert_eq!(s.land_share(d) > 0.0, a, "{cf:?}, {i} {j} to +{di} +{dj}, {t}");
                        }
                    }
                }
            }
        }
        assert!(both_land > 1000 && both_sea > 1000);
    }

    /// A shelf beside the deep sea is no land, though a smooth curve through both rises above 0.
    #[test]
    fn shelves_stay_under_water() {
        let shelf = |d: DVec3| if d.x > 0.3 { -50.0 } else { -4000.0 };
        let s = TerrainSampler::new(Arc::new(CubeField::from_fn(24, shelf)), 6_371_000.0);
        for i in 0..20_000 {
            let t = i as f64 * 0.7311;
            let d = DVec3::new(t.sin_det(), (t * 1.3).cos_det(), (t * 0.7).sin_det()).normalize();
            assert!(s.macro_height(d) < -20.0, "{d}: {} m", s.macro_height(d));
            assert!(!is_land(&s.macro_h, d));
        }
    }

    /// The surface has no steps: not at the coast, between cells or across the cube's edges.
    #[test]
    fn has_no_steps() {
        let s = scattered(24);
        let step = 1e-9; // 13 mm between the two places
        for i in 0..20_000 {
            let t = i as f64 * 0.7311;
            let mut d = DVec3::new(t.sin_det(), (t * 1.3).cos_det(), (t * 0.7).sin_det());
            if i % 4 == 0 {
                d.x = d.y.abs().max(d.z.abs()) * d.x.signum(); // on an edge of the cube
            }
            let d = d.normalize();
            let side = d.any_orthonormal_vector() * step;
            let (a, b) = ((d + side).normalize(), (d - side).normalize());
            assert!((s.land_share(a) - s.land_share(b)).abs() < 1e-5, "{d}: {} and {}", s.land_share(a), s.land_share(b));
            assert!((s.macro_height(a) - s.macro_height(b)).abs() < 0.05, "{d}: {} and {} m", s.macro_height(a), s.macro_height(b));
        }
    }
}
