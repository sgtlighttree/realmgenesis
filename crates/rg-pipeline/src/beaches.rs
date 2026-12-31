//! Beaches of a close-up. Sand gathers in bays, where the waves are weaker, near the mouths of rivers,
//! which bring it, and on low shores; headlands and cliffs stay bare rock. On Earth 31 % of the
//! shores without ice are sandy (Luijendijk et al. 2018, doi 10.1038/s41598-018-24630-6).
//!
//! Only colour: worked out from the committed land each time it is painted.

use crate::close_up::{box_mean, CloseUp};
use rg_noise::{gradient3, salt};
use rg_tectonics::util::{par_map, smoothstep};

/// [`CloseUp::photo`] has the sand in its alpha: 0.5 at the beach's inner edge, 0 and 1 this far
/// to either side, m. `planet.wgsl` has the same number.
pub const SPAN_M: f64 = 600.0;
/// How wide the widest beaches are, m.
const WIDEST_M: f64 = 300.0;
/// Pale sand, sRGB.
pub const SAND: [u8; 3] = [214, 197, 158];
/// Shallow water over sand.
const SHALLOW: [f64; 3] = [128.0, 190.0, 186.0];

/// Mud in the sea before a mouth, and further out.
const MUD_NEAR: [f64; 3] = [176.0, 160.0, 118.0];
const MUD_FAR: [f64; 3] = [104.0, 158.0, 142.0];

impl CloseUp {
    /// Per sample how far it is to the inner edge of the beach, m: above 0 on sand and in the water before
    /// it, below 0 inland. `-SPAN_M` where there is none.
    pub(crate) fn beaches(&self, seed: u64) -> Vec<f64> {
        let (n, cell) = (self.window.n, self.window.cell_m());
        let open: Vec<bool> = (0..n * n).map(|i| self.is_sea(i) && !self.is_fjord(i)).collect();
        let over = |m: f64, least: usize| ((m / cell).round() as usize).max(least);
        // How much sea lies around, in the wide bay and in the small cove.
        let water: Vec<f64> = open.iter().map(|&s| s as u8 as f64).collect();
        let (bay, cove) = (box_mean(n, &water, over(1_800.0, 6)), box_mean(n, &water, over(450.0, 3)));
        drop(water);
        // How high the land right behind the shore stands.
        let near = over(450.0, 2);
        let land = box_mean(n, &(0..n * n).map(|i| !self.is_sea(i) as u8 as f64).collect::<Vec<_>>(), near);
        let high = box_mean(n, &(0..n * n).map(|i| if self.is_sea(i) { 0.0 } else { self.top_m(i) as f64 }).collect::<Vec<_>>(), near);
        let beside = |i: usize| [i.checked_sub(1).filter(|_| !i.is_multiple_of(n)), (i % n + 1 < n).then_some(i + 1), i.checked_sub(n), Some(i + n).filter(|&j| j < n * n)].into_iter().flatten();
        let shore: Vec<usize> = (0..n * n).filter(|&i| !self.is_sea(i) && !self.is_lake(i) && beside(i).any(|j| open[j])).collect();
        // What rivers bring, spread along the coast.
        let mut mouths = vec![0.0; n * n];
        for &i in shore.iter().filter(|&&i| open[self.receiver[i] as usize]) {
            mouths[i] = (self.drainage_km2[i] as f64).sqrt();
        }
        let spread = over(3_500.0, 6);
        let brought = box_mean(n, &mouths, spread);
        let area = (2 * spread + 1).pow(2) as f64;

        let width_m = par_map(shore.len(), |k| {
            let i = shore[k];
            let d = self.window.dir((i % n) as f64, (i / n) as f64) * self.window.radius_m;
            let sheltered = ((0.50 - bay[i]) / 0.16).clamp(-1.5, 1.5) + ((0.46 - cove[i]) / 0.12).clamp(-1.8, 1.2);
            let low = 1.0 - smoothstep(8.0, 75.0, high[i] / land[i].max(0.05));
            let sand = smoothstep(4.0, 45.0, brought[i] * area);
            let chance = gradient3(d / 9_000.0, salt(seed, 0xBEAC)) + 0.7 * gradient3(d / 1_900.0, salt(seed, 0xBEAD));
            WIDEST_M * low * smoothstep(-0.45, 1.9, 0.65 * sheltered + 0.7 * sand + 0.9 * chance)
        });
        let mut out = vec![-SPAN_M; n * n];
        for (&i, &wide) in shore.iter().zip(&width_m).filter(|(_, w)| **w > 25.0) {
            let (x, y, r) = ((i % n) as i64, (i / n) as i64, (wide / cell) as i64 + 4);
            for (dx, dy) in (-r..=r).flat_map(|dy| (-r..=r).map(move |dx| (dx, dy))) {
                let (u, v) = (x + dx, y + dy);
                if u >= 0 && v >= 0 && u < n as i64 && v < n as i64 {
                    let to = (v * n as i64 + u) as usize;
                    // The water's edge is half a sample before the shore's.
                    let past = wide - ((dx * dx + dy * dy) as f64).sqrt() * cell - 0.5 * cell;
                    out[to] = out[to].max(past);
                }
            }
        }
        out
    }

    /// Shallow water over sand is paler. `sand`: from [`CloseUp::beaches`].
    fn shallows(&self, rgba: &mut [u8], sand: &[f64]) {
        for (i, px) in rgba.as_chunks_mut::<4>().0.iter_mut().enumerate().filter(|(i, _)| self.is_sea(*i)) {
            // Sea ice stays white.
            let ice = smoothstep(480.0, 600.0, px[..3].iter().map(|&c| c as f64).sum());
            let much = 0.5 * smoothstep(-160.0, 200.0, sand[i]) * (1.0 - ice);
            for (c, pale) in px.iter_mut().zip(SHALLOW) {
                *c = (*c as f64 + (pale - *c as f64) * much).round() as u8;
            }
        }
    }

    /// Mud from the rivers colours the sea before their mouths.
    fn muddy(&self, rgba: &mut [u8], world: &crate::World) {
        let mud = self.drifting_mud(&|i| self.mud_at(world, i));
        for (px, much) in rgba.as_chunks_mut::<4>().0.iter_mut().zip(&mud).filter(|(_, m)| **m > 0.0) {
            // Thick brown at the mouth, then green where it thins out.
            let (thick, much) = (*much as f64 * *much as f64, 0.8 * *much as f64);
            for ((c, near), far) in px.iter_mut().zip(MUD_NEAR).zip(MUD_FAR) {
                *c = (*c as f64 + (far + (near - far) * thick - *c as f64) * much).round() as u8;
            }
        }
    }

    /// The colours of the Satellite layer for the renderer, RGBA8: ground and water, and in alpha where
    /// the beaches end ([`SPAN_M`]). It draws the sand itself, so its edge is sharp at any zoom.
    pub fn photo(&self, world: &crate::World) -> Vec<u8> {
        let mut rgba = self.satellite(world);
        let sand = self.beaches(world.params.tectonics.seed);
        self.shallows(&mut rgba, &sand);
        self.muddy(&mut rgba, world);
        for (px, past) in rgba.as_chunks_mut::<4>().0.iter_mut().zip(&sand) {
            px[3] = ((0.5 + past / (2.0 * SPAN_M)).clamp(0.0, 1.0) * 255.0).round() as u8;
        }
        rgba
    }

    /// The same as a picture by itself, with the sand painted in.
    pub(crate) fn sandy(&self, world: &crate::World) -> Vec<u8> {
        let mut rgba = self.satellite(world);
        let sand = self.beaches(world.params.tectonics.seed);
        self.shallows(&mut rgba, &sand);
        self.muddy(&mut rgba, world);
        let cell = self.window.cell_m();
        for (i, px) in rgba.as_chunks_mut::<4>().0.iter_mut().enumerate().filter(|(i, _)| !self.is_sea(*i) && !self.is_lake(*i)) {
            let snow = smoothstep(480.0, 600.0, px[..3].iter().map(|&c| c as f64).sum());
            let much = 0.85 * (sand[i] / cell + 0.5).clamp(0.0, 1.0) * (1.0 - snow);
            for (c, pale) in px.iter_mut().zip(SAND) {
                *c = (*c as f64 + (pale as f64 - *c as f64) * much).round() as u8;
            }
        }
        rgba
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::close_up::Water;
    use glam::DVec3;
    use rg_geo::{DetMath, Window};

    /// A wavy coast, low in its left half and a cliff in its right: bays reach down, points up.
    fn wavy() -> CloseUp {
        let n = 512;
        let window = Window { centre: DVec3::X, size_m: 50_000.0, n, radius_m: 6_371_000.0 };
        let height = |i: usize| {
            let (x, y) = ((i % n) as f64, (i / n) as f64);
            let inland = y - 256.0 - 18.0 * (x * std::f64::consts::TAU / 64.0).cos_det();
            let rise = if x < 256.0 { 0.8 } else { 60.0 };
            (if inland > 0.0 { rise * (inland + 1.0) } else { inland.min(-0.5) }) as f32
        };
        let height_m: Vec<f32> = (0..n * n).map(height).collect();
        CloseUp {
            shape: Default::default(),
            id: 0,
            kept: true,
            window,
            band_m: 5_000.0,
            made_by: 0,
            water: height_m.iter().map(|h| if *h <= 0.0 { Water::Sea } else { Water::None }).collect(),
            lake_level_m: vec![f32::NAN; n * n],
            drainage_km2: vec![0.01; n * n],
            receiver: (0..(n * n) as u32).collect(),
            height_m,
        }
    }

    #[test]
    fn sand_lies_in_bays_and_not_below_cliffs() {
        let c = wavy();
        let (mut in_bays, mut on_points) = (0, 0);
        for seed in 0..12 {
            let sand = c.beaches(seed);
            for (i, _) in sand.iter().enumerate().filter(|(i, past)| **past > 0.0 && !c.is_sea(*i)) {
                let (x, y) = (i % 512, i / 512);
                assert!(x < 262, "sand below a cliff at {x}, {y}");
                assert!((0..=6).any(|k| y >= k && c.is_sea((y - k) * 512 + x)) || c.top_m(i) < 12.0, "sand far from the sea at {x}, {y}");
                *(if (x as f64 * std::f64::consts::TAU / 64.0).cos_det() > 0.0 { &mut in_bays } else { &mut on_points }) += 1;
            }
        }
        assert!(in_bays > 300 && in_bays > 3 * on_points, "{in_bays} samples of sand in bays, {on_points} on points");
    }
}
