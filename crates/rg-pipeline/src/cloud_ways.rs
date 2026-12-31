//! How the air moves for `clouds`: the climate's wind, turbulence, and lows between warm and cold air.
//! The clouds of a place are those the air had where it came from. On the way there they are bent, drawn
//! out into streaks and wound up.

use crate::clouds::{between3, Climate};
use glam::DVec3;
use rg_geo::{CubeFace, DetMath};
use rg_noise::{gradient3, pcg3d};
use rg_tectonics::util::{lerp, par_map, smoothstep};
use std::f64::consts::TAU;

/// Samples along a face: 26 km on the Earth. The ways are smooth, and joined by curves.
pub const WAY_RES: usize = 384;
/// The air is followed back so long, in steps: for small clouds, which live a few hours, and for the great
/// masses of cloud, which live for days. Small ones carried for long would be drawn out into threads.
const HOURS: [f64; 2] = [3.0, 24.0];
const STEP_H: f64 = 1.0;

/// A low: air turning around a place, each of its own size, strength and shape.
#[derive(Clone, Copy, Debug)]
pub struct Low {
    pub at: DVec3,
    /// Its long and its short axis: directions divided by how far it reaches that way.
    long: DVec3,
    short: DVec3,
    /// The wind's strength, radians per second; above 0 counterclockwise as seen from above.
    pub turn: f64,
    reach: f64,
}

/// Where warm and cold air meet, places tried in a random order.
pub fn find_lows(air: &Climate, seed: u32) -> Vec<Low> {
    const TRIES: u32 = 700;
    let far = 1e6 / air.radius_m;
    let mut found: Vec<Low> = Vec::new();
    for i in 0..TRIES {
        let dice = |k: u32| pcg3d(i, k, seed ^ 0x10F).0 as f64 / u32::MAX as f64;
        let z = 2.0 * dice(1) - 1.0;
        let (s, c) = (TAU * dice(2)).sin_cos_det();
        let at = DVec3::new((1.0 - z * z).sqrt() * c, (1.0 - z * z).sqrt() * s, z);
        // The planet's turning makes them spin: not in the tropics.
        if z.abs() < 0.42 {
            continue;
        }
        let (east, north) = crate::clouds::east_north(at);
        let warmth = |way: DVec3| air.at((at + way * far).normalize()).warmth;
        let change = DVec3::new(warmth(east) - warmth(-east), warmth(north) - warmth(-north), 0.0).length() * 0.5;
        // Many small ones, few large ones; old ones are large and slow, young ones long and thin.
        let size = 1e3 * lerp(210.0, 800.0, dice(3) * dice(3)) / air.radius_m;
        let gap = 1.7 * size + lerp(0.8e6, 2.6e6, dice(4)) / air.radius_m;
        if dice(5) >= smoothstep(3.0, 8.0, change) || found.iter().any(|o| o.at.distance(at) < gap.max(1.7 * o.reach)) {
            continue;
        }
        let longer = lerp(1.0, 2.3, dice(6) * dice(6));
        let (s, c) = lerp(-0.9, 0.9, dice(7)).sin_cos_det();
        let along = east * c + north * s * z.signum();
        let speed = lerp(7.0, 26.0, dice(8)) / air.radius_m;
        found.push(Low { at, long: along / (size * longer), short: at.cross(along) / size, turn: speed * z.signum(), reach: size * longer });
    }
    found
}

/// Where the air of each place was `HOURS` ago.
pub struct Ways {
    from: Vec<[DVec3; 2]>,
    /// How the air moves now, radians per second, at `WAY_RES`.
    flow: Vec<DVec3>,
}

impl Ways {
    pub fn new(air: &Climate, lows: &[Low], still: &[(DVec3, f64)], seed: u32) -> Self {
        let n = WAY_RES + 1;
        let place = |i: usize| {
            let uv = |k: usize| k as f64 / WAY_RES as f64 * 2.0 - 1.0;
            CubeFace::ALL[i / (n * n)].uv_to_dir(uv(i % n), uv(i / n % n))
        };
        // The flow itself is worked out once on a grid; following it reads that.
        let flow = par_map(6 * n * n, |i| flow(air, lows, still, seed, place(i)));
        let from = par_map(6 * n * n, |i| {
            let mut d = place(i);
            let dt = STEP_H * 3600.0;
            let mut out = [d; 2];
            let mut hours = 0.0;
            for (k, end) in HOURS.into_iter().enumerate() {
                while hours < end {
                    let half = (d - between3(&flow, WAY_RES, d) * (0.5 * dt)).normalize();
                    d = (d - between3(&flow, WAY_RES, half) * dt).normalize();
                    hours += STEP_H;
                }
                out[k] = d;
            }
            out
        });
        Self { from, flow }
    }

    /// How far the clouds move within an hour, radians, at `WAY_RES` on each face: along [`axes`].
    /// Typhoons turn as a whole, for their photo would be wound up.
    pub fn drift(&self, typhoons: &[(DVec3, f64)], radius_m: f64) -> Vec<[f32; 2]> {
        /// The wind of a typhoon, m/s, at a fifth of its photo's width from the middle.
        const TYPHOON_MS: f64 = 14.0;
        let n = WAY_RES + 1;
        par_map(self.flow.len(), |i| {
            let uv = |k: usize| k as f64 / WAY_RES as f64 * 2.0 - 1.0;
            let face = CubeFace::ALL[i / (n * n)];
            let d = face.uv_to_dir(uv(i % n), uv(i / n % n));
            let mut v = self.flow[i];
            for &(at, half) in typhoons {
                let far = at.distance(d) / half;
                if far < 1.0 {
                    let turns = TYPHOON_MS / radius_m / (0.4 * half) * at.z.signum() * smoothstep(1.0, 0.4, far);
                    v += at.cross(d) * turns;
                }
            }
            axes(face, d).map(|a| (v.dot(a) * 3600.0) as f32)
        })
    }

    /// A few hours ago, and a day ago.
    pub fn at(&self, d: DVec3) -> [DVec3; 2] {
        let (face, u, v) = CubeFace::from_dir(d);
        let n = WAY_RES + 1;
        let cell = |t: f64| {
            let t = (t + 1.0) * 0.5 * WAY_RES as f64;
            let first = (t.max(0.0) as usize).min(WAY_RES - 1);
            (first as i64, t - first as f64)
        };
        let ((x0, tx), (y0, ty)) = (cell(u), cell(v));
        let mut sum = [DVec3::ZERO; 2];
        for (j, share_y) in catmull_rom(ty).into_iter().enumerate() {
            let y = (y0 + j as i64 - 1).clamp(0, WAY_RES as i64) as usize;
            for (i, share_x) in catmull_rom(tx).into_iter().enumerate() {
                let x = (x0 + i as i64 - 1).clamp(0, WAY_RES as i64) as usize;
                for (sum, from) in sum.iter_mut().zip(self.from[(face as usize * n + y) * n + x]) {
                    *sum += from * (share_x * share_y);
                }
            }
        }
        sum.map(|d| d.normalize())
    }
}

/// Two directions along the ground at a place on a face, the same ones as in `planet.wgsl` (`drift_at`).
/// They change evenly all over a face; east and north turn around at the poles.
fn axes(face: CubeFace, d: DVec3) -> [DVec3; 2] {
    let beside = match face {
        CubeFace::PosX | CubeFace::NegX => DVec3::Y,
        CubeFace::PosY | CubeFace::NegY => DVec3::Z,
        CubeFace::PosZ | CubeFace::NegZ => DVec3::X,
    };
    let first = beside.cross(d).normalize();
    [first, d.cross(first)]
}

/// The shares of four samples in a row for a place between the middle two.
fn catmull_rom(t: f64) -> [f64; 4] {
    let (t2, t3) = (t * t, t * t * t);
    [0.5 * (-t3 + 2.0 * t2 - t), 0.5 * (3.0 * t3 - 5.0 * t2 + 2.0), 0.5 * (-3.0 * t3 + 4.0 * t2 + t), 0.5 * (t3 - t2)]
}

/// How the air moves, radians per second. `still`: places that are left as they are, and how far.
fn flow(air: &Climate, lows: &[Low], still: &[(DVec3, f64)], seed: u32, d: DVec3) -> DVec3 {
    let mut v = air.at(d).wind * 1.4 / air.radius_m;
    // Turbulence without sources: across the slope of a noise. Weak where nothing keeps the air turning.
    let turning = lerp(0.35, 1.0, smoothstep(0.2, 0.6, d.z.abs()));
    for (freq, speed, k) in [(3.1, 6.0, 1u32), (8.3, 2.5, 2)] {
        let e = 0.05;
        let at = |o: DVec3| gradient3(d * freq + o, seed.wrapping_add(k * 77));
        let slope = DVec3::new(at(DVec3::X * e) - at(DVec3::NEG_X * e), at(DVec3::Y * e) - at(DVec3::NEG_Y * e), at(DVec3::Z * e) - at(DVec3::NEG_Z * e)) / (2.0 * e);
        v += d.cross(slope) * (speed * turning / air.radius_m);
    }
    for low in lows {
        if low.at.distance(d) > 4.0 * low.reach {
            continue;
        }
        // Round and round along ellipses.
        let (a, b) = (d.dot(low.long), d.dot(low.short));
        let slope = low.long * a + low.short * b;
        let shorter = 1.0 / low.short.length();
        v += d.cross(slope) * (shorter * low.turn * (0.5 * (1.0 - a * a - b * b)).exp_det().min(1.65));
    }
    // A typhoon is a photo already wound up.
    let moves = still.iter().map(|&(at, far)| smoothstep(0.45, 1.0, at.distance(d) / far)).fold(1.0, f64::min);
    v * moves
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::layers::When;

    #[test]
    fn lows_turn_as_on_a_spinning_planet_and_differ() {
        let mut p = crate::WorldParams::default();
        p.tectonics.seed = 3;
        p.tectonics.res = 48;
        let air = Climate::new(&crate::generate(&p), When::Month(6), 1.0);
        let lows = find_lows(&air, 5);
        assert!(lows.len() > 8, "{} lows", lows.len());
        for low in &lows {
            assert_eq!(low.turn > 0.0, low.at.z > 0.0, "counterclockwise in the north, clockwise in the south");
        }
        let (small, large) = lows.iter().fold((f64::MAX, 0.0), |(a, b), l| (l.reach.min(a), l.reach.max(b)));
        assert!(large > 2.0 * small, "from {small:.3} to {large:.3}");
    }
}
