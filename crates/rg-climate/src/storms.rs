//! Typhoons (hurricanes, cyclones: the same thing): where they are born, the way they take and
//! where they die, from the climate's own warmth, rain and winds.
//!
//! The idea is Emanuel's (Emanuel, Ravela, Vivant & Risi 2006, "A statistical-deterministic
//! approach to hurricane risk assessment"): seeds are thrown at random, the large-scale wind
//! carries them, with a steady drift of their own towards the pole and the west ("beta drift"),
//! and the sea under them decides what becomes of them. The climate model knows only the wind
//! near the ground, so the wind higher up is guessed from it. The numbers were set on Earth
//! (`examples/storms.rs`, `docs/design/typhoons.md`).

use crate::{ClimateFields, LatLonGrid, PlanetParams};
use glam::DVec3;
use rg_geo::DetMath;
use rg_noise::pcg3d;
use std::f64::consts::{PI, TAU};

/// The way of one storm.
#[derive(Clone, Debug, PartialEq)]
pub struct Storm {
    /// 0 = January, when it was born.
    pub month: u8,
    /// Where it was every [`EVERY_H`] hours, as unit vectors.
    pub points: Vec<DVec3>,
    /// Its strongest wind there, m/s.
    pub wind: Vec<f32>,
}

/// Hours between two points of a [`Storm`].
pub const EVERY_H: f64 = 6.0;
/// From this wind on it is a storm with a name, m/s, and from this one a typhoon.
pub const NAMED: f32 = 17.5;
pub const TYPHOON: f32 = 33.0;

impl Storm {
    pub fn strongest(&self) -> f32 {
        self.wind.iter().copied().fold(0.0, f32::max)
    }

    /// The strongest wind it had within `reach` (radians) of a place; 0 if it never came.
    pub fn wind_near(&self, place: DVec3, reach: f64) -> f32 {
        let far = reach.cos_det();
        self.points.iter().zip(&self.wind).filter(|(p, _)| p.dot(place) >= far).map(|(_, &w)| w).fold(0.0, f32::max)
    }
}

/// What a storm meets, for each cell of the climate and each month.
pub struct Sky {
    w: usize,
    h: usize,
    /// The air that carries a storm, m/s east and north.
    carries: Vec<[[f32; 2]; 12]>,
    /// How different the winds near the ground and at 10 km or so are, m/s: it tears storms apart.
    shear: Vec<[f32; 12]>,
    /// The mean of the warm seas in each month, °C.
    usual: [f64; 12],
    temp: Vec<[f32; 12]>,
    rain: Vec<[f32; 12]>,
    sea: Vec<bool>,
    radius_m: f64,
    /// How much faster than Earth it turns.
    spin: f64,
}

/// What it meets at one place.
struct Here {
    carries: DVec3,
    shear: f64,
    /// °C, as if the warm seas were Earth's.
    temp: f64,
    rain: f64,
    /// 0 over land, 1 at sea.
    sea: f64,
}

impl Sky {
    /// `height`: on the climate's grid; below 0 is sea.
    pub fn new(climate: &ClimateFields, height: &LatLonGrid<f32>, planet: &PlanetParams) -> Self {
        let (w, h) = (climate.width as usize, climate.height as usize);
        assert!(height.data.len() == w * h, "the heights must be on the climate's grid");
        let smooth = |field: &[[f32; 12]]| wide_mean(field, w, h);
        let (u, v) = (smooth(&climate.wind_u), smooth(&climate.wind_v));
        // As if at sea level: mountains don't count.
        let low: Vec<[f32; 12]> = climate.temp_c.iter().zip(&height.data).map(|(t, &h)| t.map(|t| t + 0.0065 * h.max(0.0))).collect();
        let warmth = smooth(&low);
        let spin = 24.0 / planet.rotation_hours;
        let cell_m = PI * planet.radius_m / h as f64;
        let (mut carries, mut shear) = (Vec::with_capacity(w * h), Vec::with_capacity(w * h));
        for k in 0..w * h {
            let (x, y) = (k % w, k / w);
            let lat = lat_of(y, h);
            // The wind grows with height where it is warmer on one side than on the other ("thermal
            // wind"), here from the ground to 5 km up. It can't be known so at the equator.
            let turning = 1.458e-4 * spin * lat.sin_det();
            let turning = turning.signum() * turning.abs().max(3.8e-5);
            let up = 9.81 / (turning * 285.0) * 5000.0 * smoothstep(0.05, 0.25, lat.abs());
            let across = (2.0 * cell_m * lat.cos_det()).max(cell_m);
            let (mut c, mut s) = ([[0.0; 2]; 12], [0.0; 12]);
            for m in 0..12 {
                let t = |x: usize, y: usize| warmth[y * w + x % w][m] as f64;
                let north = (t(x, y.saturating_sub(1)) - t(x, (y + 1).min(h - 1))) / (2.0 * cell_m);
                let east = (t(x + 1, y) - t(x + w - 1, y)) / across;
                let more = [-up * north, up * east];
                // Friction slows the wind near the ground, and the trades' way to the equator is
                // only there: higher up the air flows back.
                // The east wind over summer's monsoons is mostly above what carries a storm.
                let along = if more[0] < 0.0 { 0.3 } else { 0.8 } * more[0];
                c[m] = [(1.2 * u[k][m] as f64 + along) as f32, (0.3 * v[k][m] as f64 + 0.5 * more[1]) as f32];
                s[m] = (2.0 * more[0]).hypot_det(2.0 * more[1]) as f32;
            }
            carries.push(c);
            shear.push(s);
        }
        // How warm the warm seas are, month by month: what counts is being warmer than the others
        // (Vecchi & Soden 2007), so a hotter planet isn't all storms.
        let sea: Vec<bool> = height.data.iter().map(|&h| h < 0.0).collect();
        let usual = std::array::from_fn(|m| {
            let (mut sum, mut all) = (0.0, 0.0);
            for k in (0..w * h).filter(|&k| sea[k] && lat_of(k / w, h).abs() < 0.35) {
                let share = lat_of(k / w, h).cos_det();
                sum += share * climate.temp_c[k][m] as f64;
                all += share;
            }
            if all > 0.0 { sum / all } else { EARTHS_WARM_SEAS }
        });
        Self { w, h, carries, shear, usual, temp: climate.temp_c.clone(), rain: climate.precip_mm.clone(), sea, radius_m: planet.radius_m, spin }
    }

    fn at(&self, d: DVec3, month: usize) -> Here {
        let (w, h) = (self.w as i64, self.h as i64);
        let x = (d.y.atan2_det(d.x) + PI) / TAU * w as f64 - 0.5;
        let y = (PI / 2.0 - d.z.clamp(-1.0, 1.0).asin_det()) / PI * h as f64 - 0.5;
        let (x0, y0) = (x.floor(), y.floor());
        let (tx, ty) = (x - x0, y - y0);
        let (mut u, mut v) = (0.0, 0.0);
        let mut here = Here { carries: DVec3::ZERO, shear: 0.0, temp: 0.0, rain: 0.0, sea: 0.0 };
        for (a, b, share) in [(0, 0, (1.0 - tx) * (1.0 - ty)), (1, 0, tx * (1.0 - ty)), (0, 1, (1.0 - tx) * ty), (1, 1, tx * ty)] {
            let k = ((y0 as i64 + b).clamp(0, h - 1) * w + (x0 as i64 + a).rem_euclid(w)) as usize;
            let c = self.carries[k][month];
            u += share * c[0] as f64;
            v += share * c[1] as f64;
            here.shear += share * self.shear[k][month] as f64;
            here.temp += share * self.temp[k][month] as f64;
            here.rain += share * self.rain[k][month] as f64;
            here.sea += share * self.sea[k] as u8 as f64;
        }
        here.temp -= 0.8 * (self.usual[month] - EARTHS_WARM_SEAS);
        let [east, north] = ways(d);
        here.carries = east * u + north * v;
        here
    }

    /// What a storm would meet at a place in a month: warmth of the sea (°C, as on Earth), rain (mm),
    /// the difference between the winds low and high (m/s). For setting the numbers.
    pub fn told(&self, d: DVec3, month: usize) -> [f64; 3] {
        let here = self.at(d, month);
        [here.temp, here.rain, here.shear]
    }

    /// The storms of `years` years. The same `seed` gives the same ones.
    pub fn storms(&self, seed: u32, years: u32) -> Vec<Storm> {
        // As many seeds for the same area, however large the planet is.
        let size = (self.radius_m / 6.371e6).powi_det(2);
        let seeds = (SEEDS * size * years as f64).round() as u32;
        (0..seeds).filter_map(|i| self.grow(seed, i)).collect()
    }

    fn grow(&self, seed: u32, i: u32) -> Option<Storm> {
        let dice = |k: u32| pcg3d(i, k, seed).0 as f64 / u32::MAX as f64;
        // Only the warm belt can have them.
        let z = 0.7 * (2.0 * dice(1) - 1.0);
        let (s, c) = (TAU * dice(2)).sin_cos_det();
        let mut at = DVec3::new((1.0 - z * z).sqrt() * c, (1.0 - z * z).sqrt() * s, z);
        let start = dice(3) * 12.0;
        let first = self.at(at, start as usize % 12);
        // Without the planet's turning no wind goes round: none are born near the equator.
        let turning = smoothstep(0.05, 0.17, z.abs() * self.spin);
        if first.sea < 0.99 || dice(4) >= smoothstep(26.0, 29.6, first.temp) * smoothstep(40.0, 190.0, first.rain) * smoothstep(24.0, 8.0, first.shear) * turning {
            return None;
        }
        // Some never find what they need.
        let luck = 0.35 + 0.65 * dice(5);
        let (mut wind, mut hours) = (15.0, 0.0);
        let mut storm = Storm { month: start as u8 % 12, points: vec![at], wind: vec![wind as f32] };
        const STEP_H: f64 = 2.0;
        while hours < 30.0 * 24.0 {
            let here = self.at(at, (start + hours / 730.0) as usize % 12);
            let [east, north] = ways(at);
            let pole = at.z.signum();
            // The weather of the day pushes it here and there.
            let push = |k: u32| (0..4).map(|n| (TAU * (hours * (n + 1) as f64 / 360.0 + dice(10 + k + n))).sin_det() / ((n + 1) as f64).sqrt()).sum::<f64>();
            let speed = here.carries + east * (2.3 * push(0) - 1.3) + north * (1.7 * push(8) + pole * 2.3);
            at = (at + speed * (STEP_H * 3600.0 / self.radius_m)).normalize();
            // The wind the sea can feed (DeMaria & Kaplan 1994, for the Atlantic), less over cool sea.
            let most = luck * (28.2 + 55.8 * (0.1813 * (here.temp + 0.5 - 30.0)).exp_det()).min(88.0) * smoothstep(19.0, 26.5, here.temp) * (1.0 - 0.6 * smoothstep(10.0, 28.0, here.shear));
            if here.sea > 0.5 {
                let days = if most > wind { 3.2 } else { 1.6 };
                wind += (most - wind) * (1.0 - (-STEP_H / (24.0 * days)).exp_det());
            } else {
                // Over land it loses what feeds it (after Kaplan & DeMaria 1995).
                wind = 9.0 + (wind - 9.0) * (-0.095 * STEP_H).exp_det();
            }
            hours += STEP_H;
            if hours % EVERY_H == 0.0 {
                storm.points.push(at);
                storm.wind.push(wind as f32);
            }
            if wind < 13.0 || at.z.abs() > 0.88 {
                break;
            }
        }
        (storm.strongest() >= NAMED && storm.points.len() > 6).then_some(storm)
    }
}

/// Seeds in a year on a planet as large as Earth. Set so that Earth has its 85 or so named storms.
const SEEDS: f64 = 1700.0;

/// The mean of Earth's seas within 20 degrees of the equator, as the model has it.
const EARTHS_WARM_SEAS: f64 = 27.0;

fn lat_of(row: usize, h: usize) -> f64 {
    PI / 2.0 - (row as f64 + 0.5) / h as f64 * PI
}

/// East and north.
fn ways(d: DVec3) -> [DVec3; 2] {
    let east = DVec3::new(-d.y, d.x, 0.0).try_normalize().unwrap_or(DVec3::Y);
    [east, d.cross(east)]
}

/// The mean over about 10 degrees both ways: a storm is carried by the wind around it, not by that
/// of one cell, and coasts and mountains near the ground don't count higher up.
fn wide_mean(field: &[[f32; 12]], w: usize, h: usize) -> Vec<[f32; 12]> {
    let reach = (h as f64 * 5.0 / 180.0).round() as i64;
    let n = (2 * reach + 1) as f32;
    let along: Vec<[f32; 12]> = (0..w * h)
        .map(|k| {
            let (x, row) = ((k % w) as i64, k / w * w);
            std::array::from_fn(|m| (-reach..=reach).map(|a| field[row + (x + a).rem_euclid(w as i64) as usize][m]).sum::<f32>() / n)
        })
        .collect();
    (0..w * h)
        .map(|k| {
            let y = (k / w) as i64;
            std::array::from_fn(|m| (-reach..=reach).map(|a| along[(y + a).clamp(0, h as i64 - 1) as usize * w + k % w][m]).sum::<f32>() / n)
        })
        .collect()
}

/// 0 at `a`, 1 at `b`, smooth between; `a` may be the larger one.
fn smoothstep(a: f64, b: f64, x: f64) -> f64 {
    let t = ((x - a) / (b - a)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A planet of sea with a warm belt 25 degrees wide on both sides, wettest in the north in
    /// July and in the south in January.
    fn sky(planet: &PlanetParams) -> Sky {
        let (w, h) = (180u32, 90u32);
        let (mut temp_c, mut precip_mm, mut wind_u) = (Vec::new(), Vec::new(), Vec::new());
        for k in 0..(w * h) as usize {
            let lat = lat_of(k / w as usize, h as usize).to_degrees();
            let summer = |m: usize| (TAU * (m as f64 - 6.5) / 12.0).cos_det() * lat.signum();
            temp_c.push(std::array::from_fn(|m| (29.5 + 1.5 * summer(m) - 30.0 * smoothstep(18.0, 75.0, lat.abs())) as f32));
            precip_mm.push(std::array::from_fn(|m| (120.0 + 110.0 * summer(m)) as f32));
            wind_u.push([if lat.abs() < 28.0 { -5.0 } else { 7.0 }; 12]);
        }
        let climate = ClimateFields { width: w, height: h, temp_c, precip_mm, koppen: LatLonGrid::filled(w, h, 0), wind_v: vec![[0.0; 12]; wind_u.len()], wind_u, current_u: Vec::new(), current_v: Vec::new(), before_paint: None };
        // One island continent on the way.
        let height = LatLonGrid::from_fn(w, h, |lat, lon| if lat.abs() < 0.7 && (-0.3..0.3).contains(&lon) { 300.0f32 } else { -4000.0 });
        Sky::new(&climate, &height, planet)
    }

    #[test]
    fn storms_are_born_in_summer_off_the_equator_and_drift_to_the_pole() {
        let sky = sky(&PlanetParams::default());
        let storms = sky.storms(3, 10);
        assert!((200..3000).contains(&storms.len()), "{} storms in 10 years", storms.len());
        assert_eq!(storms, sky.storms(3, 10), "the same seed, the same storms");
        let summer = storms.iter().filter(|s| (4..10).contains(&s.month) == (s.points[0].z > 0.0)).count();
        assert!(summer * 5 > storms.len() * 4, "{summer} of {}", storms.len());
        assert!(storms.iter().all(|s| s.points[0].z.abs() > 0.05 && s.points.len() == s.wind.len()));
        let to_pole = storms.iter().filter(|s| s.points.last().unwrap().z.abs() > s.points[0].z.abs()).count();
        assert!(to_pole * 10 > storms.len() * 8, "{to_pole} of {}", storms.len());
        // They cross no equator.
        assert!(storms.iter().all(|s| s.points.iter().all(|p| p.z.signum() == s.points[0].z.signum())));
    }

    #[test]
    fn land_ends_a_typhoon() {
        let sky = sky(&PlanetParams::default());
        let mut seen = 0;
        for s in sky.storms(3, 10) {
            // A day deep in the land: no typhoon any more.
            for k in 4..s.points.len() {
                if s.points[k - 4..=k].iter().all(|&p| sky.at(p, 0).sea == 0.0) {
                    assert!(s.wind[k] < TYPHOON);
                    seen += 1;
                }
            }
        }
        assert!(seen > 0);
    }

    #[test]
    fn a_planet_that_hardly_turns_has_none_and_a_small_one_fewer() {
        let earth = sky(&PlanetParams::default()).storms(3, 10).len();
        let slow = sky(&PlanetParams { rotation_hours: 24.0 * 60.0, ..Default::default() }).storms(3, 10).len();
        let small = sky(&PlanetParams { radius_m: 3.2e6, ..Default::default() }).storms(3, 10).len();
        assert_eq!(slow, 0);
        assert!(small * 2 < earth, "{small} and {earth}");
    }
}
