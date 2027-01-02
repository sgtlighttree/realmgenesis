//! The shape of drawn ground: how strongly a stroke works at each place, and its folds.

use super::{Line, Relief, ReliefKind};
use crate::util::{fbm, ridged, smoothstep, warp3};
use glam::DVec3;
use rg_geo::DetMath;
use rg_noise::salt;

/// A stroke, ready to be asked about places.
pub struct Shaped<'a> {
    pub relief: &'a Relief,
    pub line: Line,
    half_m: f64,
    radius_m: f64,
    salt: u32,
}

/// What a stroke does at one place.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Work {
    /// How much this place belongs to the stroke: 1 on a crest or inside a plateau, 0 outside.
    pub profile: f64,
    /// The same with folds, valleys and passes: about 1 on average where `profile` is 1.
    pub pattern: f64,
    /// Distance from the line, and how far to its left, m.
    pub distance_m: f64,
    pub side_m: f64,
    pub along_m: f64,
}

/// Folds of a range lie about this far apart, and are about this long, m.
const FOLDS_APART_M: f64 = 75_000.0;
const FOLDS_LONG_M: f64 = 240_000.0;

impl<'a> Shaped<'a> {
    pub fn new(relief: &'a Relief, id: u32, seed: u64, radius_m: f64) -> Self {
        let half_m = 500.0 * relief.width_km;
        Self { relief, line: Line::new(&relief.path, radius_m, (0.1 * half_m).max(1000.0)), half_m, radius_m, salt: salt(seed, 90).wrapping_add(id.wrapping_mul(0x9E37_79B9)) }
    }

    pub fn half_m(&self) -> f64 {
        self.half_m
    }

    /// Nothing changes further from the line than this, m.
    pub fn reach_m(&self) -> f64 {
        1.6 * self.half_m
    }

    /// None outside the stroke.
    pub fn at(&self, d: DVec3) -> Option<Work> {
        if !self.line.may_reach(d, self.reach_m()) {
            return None;
        }
        // The line wanders and its outline has bays, so nothing looks like a tube or a button.
        let half = self.half_m;
        let wander = match self.relief.kind {
            ReliefKind::Range => 0.35,
            _ => 0.75,
        };
        let shifted = (d + warp3(d, self.salt.wrapping_add(40), self.radius_m / (1.8 * half), 4) * (wander * half / self.radius_m)).normalize();
        let spot = self.line.spot(shifted, half)?;
        let noise = |k: u32, wave_m: f64, octaves: u32| fbm(d, self.salt.wrapping_add(k), self.radius_m / wave_m, octaves, 0.55);
        let (across, x) = (spot.side_m, spot.distance_m / half);
        let from_end = spot.along_m.min(self.line.length_m() - spot.along_m);
        let (profile, pattern) = match self.relief.kind {
            ReliefKind::Range => {
                let p = if x < 1.0 { 0.5 + 0.5 * (std::f64::consts::PI * x).cos_det() } else { 0.0 };
                // A long range sinks towards its ends.
                let sink = if self.line.length_m() > 2.0 * half { 0.45 + 0.55 * smoothstep(0.0, 1.2 * half, from_end) } else { 1.0 };
                let q = DVec3::new(spot.along_m / FOLDS_LONG_M, across / FOLDS_APART_M, 0.37) + DVec3::splat(0.35 * noise(7, 300_000.0, 2));
                let folds = 0.68 + 0.72 * ridged(q, self.salt.wrapping_add(20), 1.0, 3, 0.55);
                // Passes and high groups along it.
                let uneven = 1.0 + 0.35 * noise(9, 420_000.0, 2);
                (p * sink, p * sink * folds * uneven)
            }
            ReliefKind::Plateau => {
                let edge = (0.35 * half).clamp(25_000.0, 120_000.0).min(half);
                let p = 1.0 - smoothstep(half - edge, half, spot.distance_m);
                (p, p * (1.0 + 0.12 * noise(9, 350_000.0, 3)))
            }
            ReliefKind::Basin => {
                let p = 1.0 - smoothstep(0.35 * half, half, spot.distance_m);
                (p, p)
            }
        };
        (profile > 1e-3).then_some(Work { profile, pattern, distance_m: spot.distance_m, side_m: across, along_m: spot.along_m })
    }

    /// Whether this stretch of the line stands at its full height (its ends don't).
    pub fn full_height(&self, along_m: f64) -> bool {
        let from_end = along_m.min(self.line.length_m() - along_m);
        self.relief.kind != ReliefKind::Range || self.line.length_m() <= 2.4 * self.half_m || from_end >= self.half_m
    }
}
