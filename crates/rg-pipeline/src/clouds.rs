//! Clouds on one day of a month, worked out from the planet's own wind, warmth and rain
//! (`docs/design/clouds.md`). Only a picture: they are never stored and change nothing.
//!
//! The same three steps as in real weather:
//! 1. **Storms** stand where warm and cold air meet, and small strong ones over warm seas.
//! 2. **The air is followed back** for two days through wind, storms and turbulence. Where it came
//!    from decides what it carries, and the way there rolls clouds up into spirals and draws them
//!    out into streaks.
//! 3. **Clouds** are where that air is moist, and where it is warmer than the place it came to, for
//!    then it rises. Air from colder places sinks and clears.

use crate::layers::When;
use crate::World;
use glam::DVec3;
use rg_geo::{CubeFace, DetMath};
use rg_noise::{gradient3, pcg3d, salt};
use rg_tectonics::util::{bell, fbm, lerp, par_map, smoothstep, warp3};
use std::f64::consts::{PI, TAU};

/// The clouds on the cube's faces, `(res + 1)²` samples each, two bytes per sample: how much they
/// hide of the ground, and how high they stand (0 low sheets of cloud, 255 towers and storms).
#[derive(Clone, Debug)]
pub struct Clouds {
    pub res: u32,
    pub data: Vec<u8>,
}

/// Which weather: another `day`, other clouds. `amount` 1 is what the climate gives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Weather {
    pub when: When,
    pub day: u32,
    pub amount: f64,
}

impl Default for Weather {
    fn default() -> Self {
        Self { when: When::Month(6), day: 0, amount: 1.0 }
    }
}

/// Samples along a face for the way of the air, which is smooth.
const WAY_RES: usize = 384;
const HOUR_S: f64 = 3600.0;
/// How long the air is followed back: for clouds of a few 10 km, of a few 100, and of 1000 km and
/// more. Small ones don't live as long, and would be drawn out into threads.
const BACK_H: [f64; 3] = [7.0, 20.0, 46.0];
const STEP_H: f64 = 1.0;

const STREAM: u32 = 0xC10D;

/// 6 s for 1024 samples along a face on four cloud cores.
pub fn clouds(world: &World, weather: Weather, res: u32) -> Clouds {
    let seed = salt(world.params.tectonics.seed, STREAM).wrapping_add(weather.day.wrapping_mul(0x9E37_79B9));
    let sky = Sky::new(world, weather.when, seed);
    let ways = Ways::new(&sky);
    let n = res as usize + 1;
    // `off`: from the sample's place, in cells.
    let look = |i: usize, off: [f64; 2]| {
        let (face, y, x) = (i / (n * n), i / n % n, i % n);
        let (u, v) = ((x as f64 + off[0]) / res as f64, (y as f64 + off[1]) / res as f64);
        let d = CubeFace::ALL[face].uv_to_dir(u * 2.0 - 1.0, v * 2.0 - 1.0);
        let (thick, high) = sky.cloud(d, ways.at(face, u, v), weather.amount);
        [thick, high]
    };
    let bytes = |s: [f64; 2]| s.map(|x| (x * 255.0).round() as u8);
    let first = par_map(6 * n * n, |i| bytes(look(i, [0.0; 2])));
    // Edges sharper than a cell would be drawn as stairs: there the mean of the cell counts.
    let samples = par_map(6 * n * n, |i| {
        let (y, x) = (i / n % n, i % n);
        // The faces' outer samples stay as they are, or their neighbours on the next face wouldn't match.
        if x == 0 || y == 0 || x == n - 1 || y == n - 1 {
            return first[i];
        }
        let around = [first[i][0], first[i - 1][0], first[i + 1][0], first[i - n][0], first[i + n][0]];
        if around.iter().max().unwrap_or(&0) - around.iter().min().unwrap_or(&0) < SHARP {
            return first[i];
        }
        let mut sum = [0.0; 2];
        for off in [[-0.375, -0.125], [0.125, -0.375], [0.375, 0.125], [-0.125, 0.375]] {
            let one = look(i, off);
            sum = [sum[0] + 0.25 * one[0], sum[1] + 0.25 * one[1]];
        }
        bytes(sum)
    });
    Clouds { res, data: samples.into_iter().flatten().collect() }
}

/// Of 255: neighbours that differ by so much are an edge.
const SHARP: u8 = 90;

impl Clouds {
    /// (how much of the ground is hidden, how high), 0 to 1.
    pub fn at(&self, d: DVec3) -> (f64, f64) {
        let (face, u, v) = CubeFace::from_dir(d);
        let n = self.res as usize + 1;
        let (x, y) = ((u + 1.0) * 0.5 * self.res as f64, (v + 1.0) * 0.5 * self.res as f64);
        let (x0, y0) = ((x as usize).min(n - 2), (y as usize).min(n - 2));
        let (tx, ty) = (x - x0 as f64, y - y0 as f64);
        let get = |k: usize| {
            let one = |a: usize, b: usize| self.data[2 * ((face as usize * n + y0 + b) * n + x0 + a) + k] as f64 / 255.0;
            lerp(lerp(one(0, 0), one(1, 0), tx), lerp(one(0, 1), one(1, 1), tx), ty)
        };
        (get(0), get(1))
    }
}

/// A place where the air turns.
#[derive(Clone, Copy, Debug)]
struct Storm {
    at: DVec3,
    /// Where the wind is strongest, by the planet's radius.
    size: f64,
    /// Radians per second there; above 0 counterclockwise as seen from above.
    turn: f64,
    /// A hurricane: a disc with an eye.
    tropical: bool,
}

/// One cell of the climate.
#[derive(Clone, Copy, Debug, Default)]
struct Air {
    wind: DVec3,
    /// °C as if at sea level.
    warmth: f64,
    /// Share of the sky covered on a usual day.
    cover: f64,
    /// 0 to 1: how much of it are low sheets over cold water, and how much towers in moist heat.
    sheet: f64,
    tower: f64,
}

struct Sky {
    w: usize,
    h: usize,
    air: Vec<Air>,
    storms: Vec<Storm>,
    radius_m: f64,
    seed: u32,
}

impl Sky {
    fn new(world: &World, when: When, seed: u32) -> Self {
        let c = &world.climate;
        let (w, h) = (c.width as usize, c.height as usize);
        let sea = |k: usize| world.climate_heights.data[k] < 0.0;
        // How warm the sea is around the planet at each latitude, to know which water is cold.
        let usual: Vec<f64> = (0..h)
            .map(|y| {
                let wet: Vec<f64> = (y * w..(y + 1) * w).filter(|&k| sea(k)).map(|k| when.mean(&c.temp_c[k]) as f64).collect();
                wet.iter().sum::<f64>() / wet.len().max(1) as f64
            })
            .collect();
        let air = (0..w * h)
            .map(|k| {
                let (sa, ca) = (PI / 2.0 - ((k / w) as f64 + 0.5) / h as f64 * PI).sin_cos_det();
                let (so, co) = (((k % w) as f64 + 0.5) / w as f64 * TAU - PI).sin_cos_det();
                let wind = DVec3::new(-so, co, 0.0) * when.mean(&c.wind_u[k]) as f64 + DVec3::new(-sa * co, -sa * so, ca) * when.mean(&c.wind_v[k]) as f64;
                let t = when.mean(&c.temp_c[k]) as f64;
                let warmth = t + 0.0065 * world.climate_heights.data[k].max(0.0) as f64;
                // The same rain needs far more cloud in cold air, which holds little water.
                let rain = when.mean(&c.precip_mm[k]) as f64;
                let moist = rain / (16.0 * (0.055 * t.clamp(-30.0, 35.0)).exp_det());
                let mut cover = 0.82 * moist / (moist + 0.55);
                let mut sheet = 0.0;
                if sea(k) {
                    let cold = usual[k / w] - t;
                    sheet = smoothstep(0.3, 2.5, cold) * smoothstep(4.0, 12.0, t) * (1.0 - smoothstep(0.5, 1.6, moist));
                    cover = lerp(cover.max(0.3), 0.72, sheet);
                }
                Air { wind, warmth, cover, sheet, tower: smoothstep(17.0, 25.0, t) * smoothstep(0.5, 1.3, moist) }
            })
            .collect();
        let mut sky = Self { w, h, air, storms: Vec::new(), radius_m: world.params.tectonics.radius_m, seed };
        sky.storms = sky.find_storms(&|d| sea(sky.cell(d)));
        sky
    }

    /// The climate's cell at a place.
    fn cell(&self, d: DVec3) -> usize {
        let around = self.around(d);
        around.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map_or(0, |a| a.0)
    }

    fn around(&self, d: DVec3) -> [(usize, f64); 4] {
        let (w, h) = (self.w as i64, self.h as i64);
        let x = (d.y.atan2_det(d.x) + PI) / TAU * w as f64 - 0.5;
        let y = (PI / 2.0 - d.z.clamp(-1.0, 1.0).asin_det()) / PI * h as f64 - 0.5;
        let (x0, y0) = (x.floor(), y.floor());
        let (tx, ty) = (x - x0, y - y0);
        let cell = |a: i64, b: i64| ((y0 as i64 + b).clamp(0, h - 1) * w + (x0 as i64 + a).rem_euclid(w)) as usize;
        [(cell(0, 0), (1.0 - tx) * (1.0 - ty)), (cell(1, 0), tx * (1.0 - ty)), (cell(0, 1), (1.0 - tx) * ty), (cell(1, 1), tx * ty)]
    }

    fn air(&self, d: DVec3) -> Air {
        let mut sum = Air::default();
        for (k, share) in self.around(d) {
            let a = &self.air[k];
            sum.wind += a.wind * share;
            sum.warmth += a.warmth * share;
            sum.cover += a.cover * share;
            sum.sheet += a.sheet * share;
            sum.tower += a.tower * share;
        }
        sum
    }

    /// Places all over the globe, tried in a random order: a storm where the warmth changes fast, one
    /// at most every so many km.
    fn find_storms(&self, sea: &dyn Fn(DVec3) -> bool) -> Vec<Storm> {
        const TRIES: usize = 900;
        let far = 1e6 / self.radius_m;
        let mut found: Vec<Storm> = Vec::new();
        for i in 0..TRIES {
            let dice = |k: u32| pcg3d(i as u32, k, self.seed).0 as f64 / u32::MAX as f64;
            let z = 2.0 * dice(1) - 1.0;
            let (s, c) = (TAU * dice(2)).sin_cos_det();
            let at = DVec3::new((1.0 - z * z).sqrt() * c, (1.0 - z * z).sqrt() * s, z);
            // The planet's turning makes them spin: not near the equator.
            let spin = smoothstep(0.1, 0.4, z.abs()) * z.signum();
            let here = self.air(at);
            let (tropical, chance) = if z.abs() < 0.5 {
                (true, 0.12 * smoothstep(25.5, 28.0, here.warmth) * smoothstep(0.12, 0.2, z.abs()) * if sea(at) { 1.0 } else { 0.0 })
            } else {
                let (east, north) = east_north(at);
                let warmth = |way: DVec3| self.air((at + way * far).normalize()).warmth;
                let change = DVec3::new(warmth(east) - warmth(-east), warmth(north) - warmth(-north), 0.0).length() * 0.5;
                (false, smoothstep(3.0, 8.0, change) * lerp(0.25, 1.0, smoothstep(0.2, 0.6, here.cover)))
            };
            // Tropical ones are few: the size of the gap keeps them apart.
            let gap = if tropical { 2.6e6 } else { lerp(1.5e6, 2.4e6, dice(3)) } / self.radius_m;
            if spin == 0.0 || dice(4) >= chance || found.iter().any(|o| o.at.distance(at) < gap) {
                continue;
            }
            let (size_m, speed) = if tropical { (130e3, lerp(14.0, 20.0, dice(5))) } else { (lerp(380e3, 720e3, dice(6)), lerp(9.0, 27.0, dice(5))) };
            found.push(Storm { at, size: size_m / self.radius_m, turn: speed / size_m * spin, tropical });
        }
        found
    }

    /// How the air moves, radians per second, a little faster than at the ground.
    fn flow(&self, d: DVec3) -> DVec3 {
        let mut v = self.air(d).wind * 1.4 / self.radius_m;
        // Turbulence without sources: across the slope of a noise.
        // Near the equator nothing keeps the air turning.
        let turning = lerp(0.3, 1.0, smoothstep(0.2, 0.6, d.z.abs()));
        for (freq, speed, k) in [(3.6, 7.0 * turning, 1u32), (11.0, 2.6 * turning, 2)] {
            let s = self.seed.wrapping_add(k * 77);
            let e = 0.05;
            let at = |o: DVec3| gradient3(d * freq + o, s);
            let slope = DVec3::new(at(DVec3::X * e) - at(DVec3::NEG_X * e), at(DVec3::Y * e) - at(DVec3::NEG_Y * e), at(DVec3::Z * e) - at(DVec3::NEG_Z * e)) / (2.0 * e);
            v += d.cross(slope) * speed / self.radius_m;
        }
        for storm in &self.storms {
            let r = storm.at.distance(d) / storm.size;
            if r < 4.0 {
                v += storm.at.cross(d) * storm.turn * (0.5 * (1.0 - r * r)).exp_det().min(1.0);
            }
        }
        v
    }

    /// How much cloud hides the ground, and how high it stands.
    fn cloud(&self, d: DVec3, from: [DVec3; 3], amount: f64) -> (f64, f64) {
        let [near, mid, long] = from;
        let here = self.air(d);
        let s = |k: u32| self.seed.wrapping_add(1000 * k);
        // Ragged: the edge between warm and cold air is never as smooth as the flow alone draws it.
        let there = self.air((long + warp3(mid, s(12), 7.0, 4) * 0.11).normalize());
        // Warm air that came to a cold place rises.
        let rises = (there.warmth - here.warmth).clamp(-14.0, 14.0);
        let cover = lerp(here.cover, there.cover, 0.45) + 0.24 * (rises / 5.0).tanh_det();
        // Shapes, from large to small. Each follows the air as long as such clouds live.
        let large = fbm(long, s(2), 4.0, 3, 0.55);
        let middle = fbm(mid + warp3(mid, s(3), 12.0, 2) * 0.04, s(4), 16.0, 4, 0.6);
        let small = fbm(near, s(5), 70.0, 5, 0.7);
        // Towers in moist heat stand in clusters, round lumps with thin veils around them; the small
        // clouds of fair weather are lumps too.
        let clusters = fbm(near, s(1), 9.0, 3, 0.6);
        let lump = |salt: u32, freq: f64| 1.0 - 3.4 * gradient3(near * freq + warp3(near, s(9), 40.0, 2) * 0.6, s(salt)).abs();
        let lumps = 0.55 * lump(6, 30.0) + 0.45 * lump(7, 68.0);
        let lumpy = lerp(0.3, 1.0, here.tower) * (1.0 - smoothstep(1.0, 6.0, rises.abs()));
        let threads = 1.3 * large + 1.1 * middle + 0.75 * small;
        let heaps = 2.0 * clusters + 0.6 * middle + 0.55 * small + 0.36 * lumps - 0.24;
        let depth = 1.7 * (cover * amount - 0.52) + lerp(threads, heaps, lumpy);
        // Thin at the edges, never quite even inside.
        let uneven = (1.0 + 1.3 * middle + 0.9 * small + 0.35 * lumpy * lumps).clamp(0.25, 1.8);
        let depth = depth.max(0.0);
        let mut thick = 1.0 - (-3.1 * depth * uneven - 0.5 * smoothstep(0.0, 0.25, depth)).exp_det();
        // Between them, in fair weather: specks in rows and patches.
        let patches = smoothstep(-0.1, 0.35, middle + 0.6 * large + 0.5 * (cover - 0.3));
        let specks = smoothstep(0.2, 0.8, 1.1 * gradient3(near * 120.0, s(10)) + 0.7 * gradient3(near * 260.0, s(11)) + 1.3 * small + 0.8 * middle);
        thick = thick.max(0.6 * specks * patches * smoothstep(0.1, 0.35, cover));
        // Low sheets over cold water: closed cells with thin seams, open ones at the edges.
        if here.sheet > 0.02 {
            let cells = cells(near, 150.0, s(8));
            let sheet = smoothstep(-0.3, 0.4, 1.2 * (cover * amount - 0.55) + 1.2 * large + 0.8 * middle) * (0.4 + 0.45 * smoothstep(0.0, 0.5, cells));
            thick = lerp(thick, sheet, here.sheet);
        }
        let mut high = (0.35 + 0.05 * rises.max(0.0) + 0.5 * here.tower).min(1.0) * (1.0 - 0.8 * here.sheet);
        for storm in self.storms.iter().filter(|s| s.tropical) {
            let r = storm.at.distance(d) / storm.size;
            if r < 5.0 {
                // Arms that wind out from a closed disc; dry air between them.
                let (east, north) = east_north(storm.at);
                let angle = (d - storm.at).dot(north).atan2_det((d - storm.at).dot(east)) * storm.turn.signum();
                let arms = 0.5 + 0.5 * (2.0 * angle + 3.2 * (r + 0.15).ln_det() + 3.0 * middle).sin_det();
                let disc = 1.0 - smoothstep(0.9, 2.4, r + 1.6 * middle + 0.6 * small);
                let own = 1.0 - (-3.0 * (disc * 1.2 + bell(r, 2.4) * (arms - 0.35) + 0.9 * small - 0.05).max(0.0)).exp_det();
                let eye = smoothstep(0.08, 0.26, r + 0.15 * small);
                let share = 1.0 - smoothstep(1.6, 4.4, r);
                thick = lerp(thick, own * eye, share);
                high = lerp(high, 1.0, share);
            }
        }
        (thick.clamp(0.0, 1.0), high.clamp(0.0, 1.0))
    }
}

/// How far a place is from the edge between two cells of about 1/`freq`, 0 on the edge.
fn cells(d: DVec3, freq: f64, seed: u32) -> f64 {
    let p = d * freq;
    let base = p.floor();
    let (mut first, mut second) = (9.0f64, 9.0f64);
    for i in 0..27 {
        let c = base + DVec3::new((i % 3) as f64, (i / 3 % 3) as f64, (i / 9) as f64) - DVec3::ONE;
        let (a, b, e) = pcg3d(c.x as i32 as u32 ^ seed, c.y as i32 as u32, c.z as i32 as u32);
        let at = c + DVec3::new(a as f64, b as f64, e as f64) / u32::MAX as f64;
        let far = at.distance(p);
        if far < first {
            (first, second) = (far, first);
        } else {
            second = second.min(far);
        }
    }
    second - first
}

fn east_north(d: DVec3) -> (DVec3, DVec3) {
    let east = DVec3::new(-d.y, d.x, 0.0).try_normalize().unwrap_or(DVec3::Y);
    (east, d.cross(east))
}

/// Where the air of each place was some hours ago (`BACK_H`).
struct Ways {
    from: Vec<[DVec3; 3]>,
}

impl Ways {
    fn new(sky: &Sky) -> Self {
        let n = WAY_RES + 1;
        let place = |i: usize, n: usize| {
            let uv = |k: usize| k as f64 / (n - 1) as f64 * 2.0 - 1.0;
            CubeFace::ALL[i / (n * n)].uv_to_dir(uv(i % n), uv(i / n % n))
        };
        // The flow itself is worked out once on a grid; following it reads that.
        let flow = par_map(6 * n * n, |i| sky.flow(place(i, n)));
        let flow_at = |d: DVec3| {
            let (face, u, v) = CubeFace::from_dir(d);
            between(&flow, face as usize, (u + 1.0) * 0.5, (v + 1.0) * 0.5)
        };
        let from = par_map(6 * n * n, |i| {
            let mut d = place(i, n);
            let mut out = [d; 3];
            let dt = STEP_H * HOUR_S;
            let mut hours = 0.0;
            for (k, end) in BACK_H.into_iter().enumerate() {
                while hours < end {
                    let half = (d - flow_at(d) * (0.5 * dt)).normalize();
                    d = (d - flow_at(half) * dt).normalize();
                    hours += STEP_H;
                }
                out[k] = d;
            }
            out
        });
        Self { from }
    }

    /// `u` and `v` from 0 to 1 across a face. Along curves, not straight from sample to sample: where
    /// warm and cold air meet, the corners would show as steps.
    fn at(&self, face: usize, u: f64, v: f64) -> [DVec3; 3] {
        let n = WAY_RES + 1;
        let cell = |t: f64| {
            let t = t.clamp(0.0, 1.0) * WAY_RES as f64;
            let first = (t as usize).min(WAY_RES - 1);
            (first as i64, t - first as f64)
        };
        let ((x0, tx), (y0, ty)) = (cell(u), cell(v));
        let (across, down) = (catmull_rom(tx), catmull_rom(ty));
        let mut sum = [DVec3::ZERO; 3];
        for (j, share_y) in down.into_iter().enumerate() {
            let y = (y0 + j as i64 - 1).clamp(0, WAY_RES as i64) as usize;
            for (i, share_x) in across.into_iter().enumerate() {
                let x = (x0 + i as i64 - 1).clamp(0, WAY_RES as i64) as usize;
                let from = &self.from[(face * n + y) * n + x];
                for (sum, from) in sum.iter_mut().zip(from) {
                    *sum += *from * (share_x * share_y);
                }
            }
        }
        sum.map(|d| d.normalize())
    }
}

/// The shares of four samples in a row for a place between the middle two.
fn catmull_rom(t: f64) -> [f64; 4] {
    let (t2, t3) = (t * t, t * t * t);
    [0.5 * (-t3 + 2.0 * t2 - t), 0.5 * (3.0 * t3 - 5.0 * t2 + 2.0), 0.5 * (-3.0 * t3 + 4.0 * t2 + t), 0.5 * (t3 - t2)]
}

fn between(field: &[DVec3], face: usize, u: f64, v: f64) -> DVec3 {
    let (cells, shares) = corners(face, u, v);
    cells.iter().zip(shares).map(|(&c, share)| field[c] * share).sum()
}

/// The four samples around a place on a face of `WAY_RES` cells, and their shares.
fn corners(face: usize, u: f64, v: f64) -> ([usize; 4], [f64; 4]) {
    let n = WAY_RES + 1;
    let (x, y) = (u.clamp(0.0, 1.0) * WAY_RES as f64, v.clamp(0.0, 1.0) * WAY_RES as f64);
    let (x0, y0) = ((x as usize).min(WAY_RES - 1), (y as usize).min(WAY_RES - 1));
    let (tx, ty) = (x - x0 as f64, y - y0 as f64);
    let k = (face * n + y0) * n + x0;
    ([k, k + 1, k + n, k + n + 1], [(1.0 - tx) * (1.0 - ty), tx * (1.0 - ty), (1.0 - tx) * ty, tx * ty])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::layers::{dir, lat_of_row, lon_of_col};

    fn world() -> World {
        let mut p = crate::WorldParams::default();
        p.tectonics.seed = 3;
        p.tectonics.res = 48;
        crate::generate(&p)
    }

    #[test]
    fn skies_follow_the_climate() {
        let world = world();
        let c = clouds(&world, Weather::default(), 128);
        assert_eq!(c.data, clouds(&world, Weather::default(), 128).data);
        // The mean over many places, driest and wettest quarter of the warm ones.
        let mut warm: Vec<(f32, f64)> = Vec::new();
        let (mut hidden, mut area) = (0.0, 0.0);
        let (w, h) = (world.climate.width, world.climate.height);
        for y in 0..h {
            for x in 0..w {
                let (lat, k) = (lat_of_row(y, h), (y * w + x) as usize);
                let thick = c.at(dir(lat, lon_of_col(x, w))).0;
                hidden += thick * lat.cos_det();
                area += lat.cos_det();
                if world.climate.temp_c[k][6] > 20.0 && world.climate_heights.data[k] > 0.0 {
                    warm.push((world.climate.precip_mm[k][6], thick));
                }
            }
        }
        // The Earth: about two thirds, thin clouds included.
        let share = hidden / area;
        assert!((0.25..0.65).contains(&share), "{share:.2} hidden");
        warm.sort_by(|a, b| a.0.total_cmp(&b.0));
        let quarter = warm.len() / 4;
        let mean = |part: &[(f32, f64)]| part.iter().map(|p| p.1).sum::<f64>() / part.len() as f64;
        let (dry, wet) = (mean(&warm[..quarter]), mean(&warm[3 * quarter..]));
        assert!(dry < 0.12 && wet > 0.3, "deserts {dry:.2}, rainy lands {wet:.2}");
    }

    #[test]
    fn another_day_or_month_has_other_clouds() {
        let world = world();
        let one = Weather::default();
        let first = clouds(&world, one, 48).data;
        for other in [Weather { day: 1, ..one }, Weather { when: When::Month(0), ..one }, Weather { amount: 0.5, ..one }] {
            let changed = clouds(&world, other, 48).data.iter().zip(&first).filter(|(a, b)| a.abs_diff(**b) > 20).count();
            assert!(changed > first.len() / 20, "{other:?}: {changed}");
        }
        let hides = |data: &[u8]| data.iter().step_by(2).map(|&v| v as u64).sum::<u64>();
        assert!(hides(&clouds(&world, Weather { amount: 0.5, ..one }, 48).data) < hides(&first));
    }

    /// The faces' shared edges are the same places, so they must have the same clouds.
    #[test]
    fn no_seams_between_the_faces() {
        let world = world();
        let res = 64;
        let c = clouds(&world, Weather::default(), res);
        let n = res as usize + 1;
        let mut seen = std::collections::BTreeMap::new();
        for i in 0..6 * n * n {
            let (face, y, x) = (i / (n * n), i / n % n, i % n);
            if x > 0 && y > 0 && x < n - 1 && y < n - 1 {
                continue;
            }
            let uv = |k: usize| k as f64 / res as f64 * 2.0 - 1.0;
            let d = CubeFace::ALL[face].uv_to_dir(uv(x), uv(y));
            let key = (d * 1e6).round().as_ivec3().to_array();
            let here = c.data[2 * i];
            let before = *seen.entry(key).or_insert(here);
            assert!(before.abs_diff(here) <= 3, "{before} and {here} at {d}");
        }
    }

    #[test]
    fn storms_turn_as_on_a_spinning_planet() {
        let world = world();
        let sky = Sky::new(&world, When::Month(6), 5);
        assert!(sky.storms.len() > 8, "{} storms", sky.storms.len());
        for s in &sky.storms {
            assert_eq!(s.turn > 0.0, s.at.z > 0.0, "counterclockwise in the north, clockwise in the south");
        }
    }
}
