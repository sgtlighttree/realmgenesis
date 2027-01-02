//! What the ground on the page is like: heights, lakes, how rough it is, and what grows there.

use super::page::Page;
use super::trace::Grid;
use crate::World;
use crate::export_raster::Ground;
use crate::layers::ClimateSample;
use crate::picture::seen_at;
use rg_geo::DetMath;
use glam::DVec2;

/// Points between two samples of the ground, on A3.
const STEP: f64 = 0.8;
/// And of the climate, which changes slowly.
const COARSE: f64 = 4.0;
/// Around the map, so that nothing ends at its edge.
const AROUND: f64 = 9.0;

/// What covers the land, 0..1 each.
#[derive(Clone, Copy, Debug, Default)]
pub struct Cover {
    pub broadleaf: f32,
    pub conifer: f32,
    pub jungle: f32,
    pub desert: f32,
    pub grass: f32,
    /// Wet enough for a marsh where the ground is flat.
    pub wet: f32,
}

pub struct Survey {
    /// Metres above the sea; 0 and less is sea.
    pub height: Grid,
    /// Over 0 inside lakes.
    pub lake: Grid,
    /// Points to the nearest land, for places at sea.
    pub offshore: Grid,
    /// Points to the nearest water, for places on land.
    pub inland: Grid,
    /// The ground without its valleys and tops, m, as far as symbols need it.
    pub calm: Grid,
    /// How far the ground goes up and down around a place, m.
    pub rough: Grid,
    cover: Vec<Cover>,
    coarse: Grid,
}

impl Survey {
    pub fn new(world: &World, page: &Page) -> Self {
        let ground = Ground::new(world);
        let (from, to) = (page.map[0] - AROUND, page.map[1] + AROUND);
        let height = Grid::fill(from, to, STEP, |p| seen_at(world, &ground, page.unplace(p)).height_m);
        // A lake of a close-up is known sample by sample: soften its steps.
        let lake = Grid::fill(from, to, STEP, |p| {
            let d = page.unplace(p);
            let margin = ground.lake_margin(d);
            if margin <= 0.0 && !world.close_ups.is_empty() && seen_at(world, &ground, d).lake { 0.2 } else { margin as f32 }
        });
        let offshore = height.distance(|k| height.data[k] > 0.0);
        let inland = height.distance(|k| height.data[k] <= 0.0 || lake.data[k] > 0.0);
        let land = height.map(|k| height.data[k].max(0.0));
        let calm = land.blurred(5.0);
        let off = land.map(|k| (land.data[k] - calm.data[k]) * (land.data[k] - calm.data[k]));
        let mean = off.blurred(5.0);
        // The lie of the slope counts too: a smooth steep flank is not a plain.
        let slope = calm.map(|k| {
            let (x, y) = (k % calm.cols, k / calm.cols);
            let v = |x: usize, y: usize| calm.data[y * calm.cols + x];
            let dx = v((x + 4).min(calm.cols - 1), y) - v(x.saturating_sub(4), y);
            let dy = v(x, (y + 4).min(calm.rows - 1)) - v(x, y.saturating_sub(4));
            (dx * dx + dy * dy).sqrt()
        });
        // Over fewer kilometres the same mountains differ less in height. Not at the water, where the
        // drop to the sea would become a fence of mountains.
        let closer = (3.0 / page.km_per_pt).powf_det(0.6).clamp(1.0, 3.0) as f32 - 1.0;
        let rough = mean.map(|k| (1.0 + closer * ((inland.data[k] - 12.0) / 24.0).clamp(0.0, 1.0)) * (mean.data[k].max(0.0).sqrt() + 0.35 * slope.data[k]));
        let coarse = Grid::fill(from, to, COARSE, |_| 0.0);
        let people = world.alive.as_ref().map(|a| &a.society.rural_per_km2);
        let cover = rg_tectonics::util::par_map(coarse.data.len(), |k| {
            let p = coarse.at(k);
            let d = page.unplace(p);
            let h = height.get(p).max(1.0);
            let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
            let farmed = people.map_or(0.0, |f| f.sample(d).max(0.0));
            cover_of(&ClimateSample::at(world, lat, lon, h), lat, farmed)
        });
        Self { height, lake, offshore, inland, calm, rough, cover, coarse }
    }

    pub fn cover(&self, p: DVec2) -> Cover {
        self.cover[self.coarse.nearest(p)]
    }

    pub fn is_land(&self, p: DVec2) -> bool {
        self.height.get(p) > 0.0 && self.lake.get(p) <= 0.0
    }
}

/// Slowly from 0 at `a` to 1 at `b`.
pub fn step(a: f32, b: f32, x: f32) -> f32 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// From warmth and rain, by the same measures as the colours of the globe (`layers::ground_tone`).
/// `farmed`: people per km² on the land, who have cut the woods for their fields.
pub fn cover_of(s: &ClimateSample, lat: f64, farmed: f32) -> Cover {
    let mean = s.t.iter().sum::<f32>() / 12.0;
    let coldest = s.t.iter().copied().fold(f32::MAX, f32::min);
    let warmest = s.t.iter().copied().fold(f32::MIN, f32::max);
    let rain: f32 = s.p.iter().sum();
    let summer: f32 = (0..12).filter(|m| (3..=8).contains(m) == (lat >= 0.0)).map(|m| s.p[m]).sum();
    let need = (10.0 * (2.0 * mean + 28.0 * summer / rain.max(1.0))).max(80.0);
    let moist = rain / need;
    // Trees need a month over 10 degrees (Köppen's tree line).
    let trees = step(1.05, 2.0, moist) * step(9.0, 12.0, warmest) * (1.0 - 0.75 * step(15.0, 60.0, farmed));
    let hot = step(15.0, 19.0, coldest) * step(1.5, 2.4, moist);
    let cold = 1.0 - step(-5.0, 1.5, coldest);
    let ice = 1.0 - step(-0.5, 1.5, warmest);
    Cover {
        jungle: trees * hot,
        conifer: trees * (1.0 - hot) * cold,
        broadleaf: trees * (1.0 - hot) * (1.0 - cold),
        desert: (1.0 - step(0.3, 0.55, moist)) * step(2.0, 8.0, mean) * (1.0 - ice),
        grass: step(0.55, 0.8, moist) * (1.0 - step(1.0, 1.4, moist)) * step(9.0, 12.0, warmest),
        wet: step(1.4, 2.6, moist) * step(6.0, 10.0, warmest),
    }
}
