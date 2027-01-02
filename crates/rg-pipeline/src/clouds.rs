//! Clouds on one day of a month (`docs/design/clouds.md`). Only a picture: they are never stored and
//! change nothing.
//!
//! Half worked out, half real. The planet's own wind, warmth and rain decide where there is cloud and
//! what shape the great masses of it take; pieces of real sky, seen by weather satellites over the
//! Pacific (`sky_pieces`), give the small shapes, which are far too rich for formulas:
//! 1. **Typhoons** are laid first, over warm seas: whole photos.
//! 2. **A quilt of real sky** covers the rest. Of many tries for a place the piece is taken that fits
//!    best: seas as warm there as here, as much cloud as the climate gives, and clouds that go on in what
//!    already lies beside it. It is cut to shape where both skies look the same.
//! 3. **The wind carries it** (`cloud_ways`): the small clouds for a few hours, the great masses for a
//!    day, which winds them up around lows and draws them out into fronts.
//! 4. **How much cloud** follows from the climate, from those masses, and from whether the air rises:
//!    warm air that came to a cold place does. Thin clouds go first where there should be fewer.

use rg_climate::storms::{EVERY_H, Sky, TYPHOON};
use crate::cloud_ways::{find_lows, Ways, WAY_RES};
use crate::layers::When;
use crate::sky_pieces::PIECES;
use crate::World;
use glam::DVec3;
use rg_geo::{CubeFace, DetMath};
use rg_noise::{pcg3d, salt};
use rg_tectonics::util::{lerp, par_map, par_map_heavy, smoothstep, warp3};
use std::collections::BinaryHeap;
use std::f64::consts::{PI, TAU};
use std::sync::OnceLock;

/// The clouds on the cube's faces, `(res + 1)²` samples each, two bytes per sample: how much they
/// hide of the ground, and how high they stand (0 low sheets of cloud, 255 towers and storms).
#[derive(Clone, Debug)]
pub struct Clouds {
    pub res: u32,
    pub data: Vec<u8>,
    /// How far they move within an hour, radians, `(drift_res + 1)²` samples a face
    /// ([`Ways::drift`]).
    pub drift_res: u32,
    pub drift: Vec<[f32; 2]>,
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

const STREAM: u32 = 0xC10D;

pub fn clouds(world: &World, weather: Weather, res: u32) -> Clouds {
    let seed = salt(world.params.tectonics.seed, STREAM).wrapping_add(weather.day.wrapping_mul(0x9E37_79B9));
    let air = Climate::new(world, weather.when, weather.amount);
    let quilt = Quilt::new(&air, seed);
    let still: Vec<(DVec3, f64)> = quilt.laid.iter().filter(|l| PIECES[l.piece].typhoon).map(|l| (l.at, l.half)).collect();
    let ways = Ways::new(&air, &find_lows(&air, seed), &still, seed);
    let more = quilt.more(&air, &ways);
    let n = res as usize + 1;
    let cell = PI / 2.0 / res as f64;
    let samples = par_map(6 * n * n, |i| {
        let uv = |k: usize| k as f64 / res as f64 * 2.0 - 1.0;
        let d = CubeFace::ALL[i / (n * n)].uv_to_dir(uv(i % n), uv(i / n % n));
        let [from, _] = ways.at(d);
        let thick = with_more(quilt.at(from, cell), between(&more, MORE_RES, d));
        // Towers and storms are thick over a wide area. In the cold the air is not as deep.
        let wide = quilt.at(from, WIDE_M / air.radius_m);
        let high = 0.12 + 0.88 * smoothstep(0.3, 0.95, wide) * lerp(0.55, 1.0, smoothstep(8.0, 24.0, air.at(d).warmth));
        [thick, high].map(|x| (x.clamp(0.0, 1.0) * 255.0).round() as u8)
    });
    Clouds { res, data: samples.into_iter().flatten().collect(), drift_res: WAY_RES as u32, drift: ways.drift(&still, air.radius_m) }
}

const WIDE_M: f64 = 60e3;

impl Clouds {
    /// (how much of the ground is hidden, how high), 0 to 1.
    pub fn at(&self, d: DVec3) -> (f64, f64) {
        let ([a, b, c, e], shares) = corners(self.res as usize, d);
        let get = |k: usize| {
            let one = |cell: usize| self.data[2 * cell + k] as f64 / 255.0;
            one(a) * shares[0] + one(b) * shares[1] + one(c) * shares[2] + one(e) * shares[3]
        };
        (get(0), get(1))
    }
}

/// The four samples around a place on a cube with `(res + 1)²` samples per face, and their shares.
fn corners(res: usize, d: DVec3) -> ([usize; 4], [f64; 4]) {
    let (face, u, v) = CubeFace::from_dir(d);
    let n = res + 1;
    let (x, y) = ((u + 1.0) * 0.5 * res as f64, (v + 1.0) * 0.5 * res as f64);
    let (x0, y0) = ((x.max(0.0) as usize).min(res - 1), (y.max(0.0) as usize).min(res - 1));
    let (tx, ty) = (x - x0 as f64, y - y0 as f64);
    let k = (face as usize * n + y0) * n + x0;
    ([k, k + 1, k + n, k + n + 1], [(1.0 - tx) * (1.0 - ty), tx * (1.0 - ty), (1.0 - tx) * ty, tx * ty])
}

pub(crate) fn between3(field: &[DVec3], res: usize, d: DVec3) -> DVec3 {
    let (cells, shares) = corners(res, d);
    cells.iter().zip(shares).map(|(&c, share)| field[c] * share).sum()
}

fn between(field: &[f64], res: usize, d: DVec3) -> f64 {
    let (cells, shares) = corners(res, d);
    cells.iter().zip(shares).map(|(&c, share)| field[c] * share).sum()
}

/// One value for every sample of a cube with `res` cells along a face.
fn on_cube<T: Copy + Default + Send>(res: usize, f: impl Fn(DVec3) -> T + Sync + Send) -> Vec<T> {
    let n = res + 1;
    let uv = |k: usize| k as f64 / res as f64 * 2.0 - 1.0;
    par_map(6 * n * n, |i| f(CubeFace::ALL[i / (n * n)].uv_to_dir(uv(i % n), uv(i / n % n))))
}

/// A piece of real sky, square, seen from straight above, turned as in the north: the pole is up.
pub(crate) struct Piece {
    /// How much the clouds hide, grey, 0 to 255.
    pub jpeg: &'static [u8],
    /// How far from the equator its middle was, degrees.
    pub lat: f64,
    /// How wide it is.
    pub km: f64,
    pub typhoon: bool,
}

/// A piece unpacked: the picture, then each time half as many pixels a side.
#[derive(Clone, Default)]
struct Picture {
    px: usize,
    levels: Vec<Vec<u8>>,
}

impl Picture {
    fn new(piece: &Piece) -> Self {
        let options = zune_jpeg::zune_core::options::DecoderOptions::default().jpeg_set_out_colorspace(zune_jpeg::zune_core::colorspace::ColorSpace::Luma);
        let mut decoder = zune_jpeg::JpegDecoder::new_with_options(zune_jpeg::zune_core::bytestream::ZCursor::new(piece.jpeg), options);
        let mut first = decoder.decode().expect("the pieces are part of the program");
        // The faintest is noise of the JPEG, which would show as squares over clear sea.
        const NOISE: u32 = 11;
        for v in &mut first {
            *v = ((*v as u32).saturating_sub(NOISE) * 255 / (255 - NOISE)) as u8;
        }
        let px = decoder.dimensions().map_or(0, |(w, _)| w);
        let mut levels = vec![first];
        let mut wide = px;
        while wide % 2 == 0 && wide > 8 {
            let last = &levels[levels.len() - 1];
            let half = wide / 2;
            let mean = |i: usize| {
                let k = i / half * 2 * wide + i % half * 2;
                ((last[k] as u32 + last[k + 1] as u32 + last[k + wide] as u32 + last[k + wide + 1] as u32 + 2) / 4) as u8
            };
            levels.push((0..half * half).map(mean).collect());
            wide = half;
        }
        Self { px, levels }
    }

    /// `x` and `y` from -1 to 1, right and up. `level` 1 has half the pixels a side, and so on.
    fn at(&self, x: f64, y: f64, level: f64) -> f64 {
        let level = level.clamp(0.0, self.levels.len() as f64 - 1.0);
        let (l, t) = (level as usize, level.fract());
        let one = |l: usize| {
            let px = self.px >> l;
            let at = |v: f64| {
                let v = ((v + 1.0) * 0.5 * px as f64 - 0.5).clamp(0.0, px as f64 - 1.001);
                (v as usize, v.fract())
            };
            let ((x0, tx), (y0, ty)) = (at(x), at(-y));
            let get = |a: usize, b: usize| self.levels[l][(y0 + b) * px + x0 + a] as f64;
            lerp(lerp(get(0, 0), get(1, 0), tx), lerp(get(0, 1), get(1, 1), tx), ty) / 255.0
        };
        if t < 0.02 {
            one(l)
        } else {
            lerp(one(l), one(l + 1), t)
        }
    }
}

fn pictures() -> &'static [Picture] {
    static ONCE: OnceLock<Vec<Picture>> = OnceLock::new();
    ONCE.get_or_init(|| par_map_heavy(PIECES.len(), |i| Picture::new(&PIECES[i])))
}

/// °C at the sea on the Earth, where the pieces come from.
fn earth_warmth(lat_deg: f64) -> f64 {
    27.5 - 36.0 * lat_deg.to_radians().sin_det().powi_det(2)
}

/// A piece in its place on the planet.
#[derive(Clone, Copy, Debug)]
struct Laid {
    piece: usize,
    at: DVec3,
    /// To the right and to the top of the picture.
    right: DVec3,
    up: DVec3,
    /// Half its width, by the planet's radius.
    half: f64,
}

/// A piece ends in a square with its corners cut off: there satellites look too much from the side.
const REACH: f64 = 1.14;

impl Laid {
    /// Turned by `turn` from north. In the south everything is mirrored, for storms turn the other way there.
    fn new(piece: usize, at: DVec3, turn: f64, half: f64) -> Self {
        let (east, north) = east_north(at);
        let pole = if at.z < 0.0 { -north } else { north };
        let (s, c) = turn.sin_cos_det();
        Self { piece, at, right: east * c + pole * s, up: pole * c - east * s, half }
    }

    fn place(&self, x: f64, y: f64) -> DVec3 {
        let (x, y) = (x * self.half, y * self.half);
        self.right * x + self.up * y + self.at * (1.0 - x * x - y * y).max(0.0).sqrt()
    }

    /// Where a place is in the picture, -1 to 1.
    fn local(&self, d: DVec3) -> Option<(f64, f64)> {
        let (x, y) = (d.dot(self.right) / self.half, d.dot(self.up) / self.half);
        (d.dot(self.at) > 0.0 && inside(x, y)).then_some((x, y))
    }

    /// `cell`: how large the asked place is, by the planet's radius.
    fn look(&self, d: DVec3, cell: f64) -> f64 {
        let picture = &pictures()[self.piece];
        let level = (cell * picture.px as f64 / (2.0 * self.half)).max(1.0).ln_det() / std::f64::consts::LN_2;
        picture.at(d.dot(self.right) / self.half, d.dot(self.up) / self.half, level)
    }
}

fn inside(x: f64, y: f64) -> bool {
    x.abs().max(y.abs()) < 0.985 && x * x + y * y < REACH * REACH
}

/// How far beside a cut both skies show, by the planet's radius: 60 km on the Earth.
const SOFT: f64 = 0.0095;
/// For how much cloud a piece has around a place, by its half width.
const WIDE_LOOK: f64 = 0.27;
const NONE: u16 = u16::MAX;
/// Samples along a face that say which piece lies where: 39 km on the Earth.
const LABEL_RES: usize = 256;
/// Cells along a piece's side when it is cut to shape, and when tries are compared.
const CUT: usize = 128;
const TRY: usize = 28;
/// So many of the tries are compared in full, the best after a rough look.
const BEST: usize = 40;
/// Tries per piece and place.
const TRIES: u32 = 9;

struct Quilt {
    laid: Vec<Laid>,
    /// On the cube, `LABEL_RES`: which of `laid`.
    labels: Vec<u16>,
    /// On the cube, `LABEL_RES`: another piece lies near.
    cut: Vec<bool>,
    radius_m: f64,
    seed: u32,
}

impl Quilt {
    fn new(air: &Climate, seed: u32) -> Self {
        let n = LABEL_RES + 1;
        let mut q = Self { laid: Vec::new(), labels: vec![NONE; 6 * n * n], cut: Vec::new(), radius_m: air.radius_m, seed };
        for storm in find_typhoons(air, seed) {
            q.lay(storm);
        }
        // The climate below, once for all tries.
        let ground = on_cube(LABEL_RES, |d| air.at(d));
        // Then all over the globe, along a spiral from pole to pole, so each lies next to the one before.
        let typical = half_width(4400.0, air.radius_m);
        let count = (4.0 * PI / (typical * typical) * 1.1) as u32;
        for i in 0..count {
            let z = 1.0 - (2.0 * i as f64 + 1.0) / count as f64;
            let (s, c) = (i as f64 * 2.399_963_229_728_653).sin_cos_det();
            let r = (1.0 - z * z).sqrt();
            let at = DVec3::new(r * c, r * s, z);
            let tries: Vec<Laid> = (0..PIECES.len()).filter(|&p| !PIECES[p].typhoon).flat_map(|p| (0..TRIES).map(move |t| (p, t))).map(|(p, t)| q.attempt(p, at, i, t)).collect();
            let rough = par_map_heavy(tries.len(), |k| q.cost(&tries[k], &ground, TRY / 2));
            let mut best: Vec<usize> = (0..tries.len()).collect();
            best.sort_by(|&a, &b| rough[a].total_cmp(&rough[b]));
            best.truncate(BEST);
            let costs = par_map_heavy(best.len(), |k| q.cost(&tries[best[k]], &ground, TRY));
            if let Some((k, _)) = costs.iter().enumerate().min_by(|a, b| a.1.total_cmp(b.1)) {
                q.lay(tries[best[k]]);
            }
        }
        q.cut = on_cube(LABEL_RES, |d| {
            let (east, north) = east_north(d);
            let own = q.labels[nearest(d)];
            (0..16).any(|i| {
                let (s, c) = (i as f64 * TAU / 8.0).sin_cos_det();
                let far = if i < 8 { 1.3 } else { 2.6 };
                q.labels[nearest((d + (east * c + north * s) * (far * SOFT)).normalize())] != own
            })
        });
        q
    }

    /// A piece near a place, moved, turned and stretched a little.
    fn attempt(&self, piece: usize, at: DVec3, place: u32, t: u32) -> Laid {
        let (a, b, c) = pcg3d(place * 64 + t, piece as u32, self.seed ^ 0x51);
        let (e, _, _) = pcg3d(place * 64 + t, piece as u32, self.seed ^ 0x52);
        let dice = [a, b, c, e].map(|v| v as f64 / u32::MAX as f64 * 2.0 - 1.0);
        let half = half_width(PIECES[piece].km, self.radius_m) * (1.0 + 0.12 * dice[0]);
        let (east, north) = east_north(at);
        let at = (at + (east * dice[1] + north * dice[2]) * 0.3 * half).normalize();
        Laid::new(piece, at, 0.35 * dice[3], half)
    }

    /// How badly a piece fits: 0 is perfect.
    fn cost(&self, new: &Laid, ground: &[Air], n: usize) -> f64 {
        let cell = 2.0 * new.half / n as f64;
        let earth_deg = PIECES[new.piece].km / 111.2;
        let (mut count, mut warmth, mut cover, mut both, mut differ) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..n * n {
            let (x, y) = in_grid(i, n);
            if !inside(x, y) {
                continue;
            }
            let d = new.place(x, y);
            let here = new.look(d, cell);
            let k = nearest(d);
            let a = ground[k];
            let lat = PIECES[new.piece].lat + 0.5 * earth_deg * y;
            count += 1.0;
            warmth += ((a.warmth.max(4.0) - earth_warmth(lat)) / 7.0).powi_det(2).min(4.0);
            cover += (new.look(d, WIDE_LOOK * new.half) - a.hides).abs();
            let old = self.labels[k];
            if old != NONE {
                both += 1.0;
                differ += (self.laid[old as usize].look(d, cell) - here).abs();
            }
        }
        // The same storm must not stand twice in one view.
        let again: f64 = self.laid.iter().filter(|o| o.piece == new.piece).map(|o| 0.12 + 0.5 * smoothstep(1.3, 0.5, o.at.distance(new.at))).sum();
        0.5 * warmth / count + 2.0 * cover / count + 1.6 * differ / f64::max(both, 1.0) + again
    }

    /// Puts a piece over what is there. Where both have sky, the cut runs through places where they look
    /// the same: from inside and from outside, the places that differ most are taken first, so what is
    /// left for the cut are those that differ least.
    fn lay(&mut self, new: Laid) {
        const OLD: u8 = 1;
        const NEW: u8 = 2;
        // Beyond where only one of them has sky the cut must not simply follow the border: those go first.
        const FIRST: u32 = 2000;
        let cell = 2.0 * new.half / CUT as f64;
        // The middle of a typhoon stays whole, whatever comes later.
        let core = if PIECES[new.piece].typhoon { 0.5 } else { 0.3 };
        let cells = par_map(CUT * CUT, |i| {
            let (x, y) = in_grid(i, CUT);
            let d = new.place(x, y);
            let old = self.labels[nearest(d)];
            if !inside(x, y) {
                return (OLD, FIRST);
            }
            if old == NONE {
                return (NEW, FIRST);
            }
            let other = &self.laid[old as usize];
            if PIECES[other.piece].typhoon && other.at.distance(d) < 0.55 * other.half {
                return (OLD, FIRST);
            }
            let differ = ((other.look(d, cell) - new.look(d, cell)).abs() * 1000.0) as u32;
            (if x * x + y * y < core * core { NEW } else { 0 }, differ)
        });
        let mut side: Vec<u8> = cells.iter().map(|c| c.0).collect();
        let mut next: BinaryHeap<(u32, usize)> = (0..CUT * CUT).filter(|&i| side[i] != 0).map(|i| (cells[i].1, i)).collect();
        while let Some((_, i)) = next.pop() {
            let (x, y) = (i % CUT, i / CUT);
            let around = [(x > 0).then(|| i - 1), (x + 1 < CUT).then(|| i + 1), (y > 0).then(|| i - CUT), (y + 1 < CUT).then(|| i + CUT)];
            for k in around.into_iter().flatten() {
                if side[k] == 0 {
                    side[k] = side[i];
                    next.push((cells[k].1, k));
                }
            }
        }
        let name = self.laid.len() as u16;
        let labels = &self.labels;
        let changed = on_cube(LABEL_RES, |d| {
            new.local(d).is_some_and(|(x, y)| {
                let at = |v: f64| (((v + 1.0) * 0.5 * CUT as f64) as usize).min(CUT - 1);
                side[at(-y) * CUT + at(x)] == NEW || labels[nearest(d)] == NONE
            })
        });
        for (label, changed) in self.labels.iter_mut().zip(changed) {
            if changed {
                *label = name;
            }
        }
        self.laid.push(new);
    }

    /// The sky at a place, `cell` large (by the planet's radius).
    fn at(&self, d: DVec3, cell: f64) -> f64 {
        let near = nearest(d);
        if !self.cut[near] {
            return self.laid[self.labels[near] as usize].look(d, cell);
        }
        // Near a cut both skies show, over `SOFT` and ragged, not along the samples' squares.
        let ragged = d + warp3(d, self.seed ^ 0x77, 90.0, 3) * 0.006;
        let (east, north) = east_north(d);
        let mut shares: [(u16, f64); 20] = [(NONE, 0.0); 20];
        for (k, off) in [DVec3::ZERO, east, -east, north, -north].into_iter().enumerate() {
            let (cells, share) = corners(LABEL_RES, (ragged + off * SOFT).normalize());
            for j in 0..4 {
                shares[4 * k + j] = (self.labels[cells[j]], 0.2 * share[j]);
            }
        }
        let mut sum = 0.0;
        for i in 0..shares.len() {
            let (label, mut share) = shares[i];
            if label == NONE {
                continue;
            }
            for other in &mut shares[i + 1..] {
                if other.0 == label {
                    share += other.1;
                    other.0 = NONE;
                }
            }
            sum += share * self.laid[label as usize].look(d, cell);
        }
        sum
    }

    /// How much more or less cloud there should be than the pieces have (`with_more`), on the cube,
    /// `MORE_RES`: what the climate wants, and more where warm air came to a cold place, for it rises
    /// there. Cold air that came to a warm place sinks and clears.
    fn more(&self, air: &Climate, ways: &Ways) -> Vec<f64> {
        let reach = MORE_M / self.radius_m;
        let sky = on_cube(LABEL_RES, |d| self.at(ways.at(d)[0], reach / 4.0));
        // The great masses, as they lay a day ago, and what they usually are around there.
        let masses = |d: DVec3| self.at(d, MASS_M / self.radius_m);
        on_cube(MORE_RES, |d| {
            let (east, north) = east_north(d);
            let around: Vec<f64> = (0..AROUND)
                .map(|i| {
                    let (x, y) = in_grid(i, 5);
                    between(&sky, LABEL_RES, (d + (east * x + north * y) * reach).normalize())
                })
                .collect();
            let mean = |more: f64| around.iter().map(|&v| with_more(v, more)).sum::<f64>() / AROUND as f64;
            let typhoon = self.laid.iter().filter(|l| PIECES[l.piece].typhoon).map(|l| smoothstep(0.9, 0.5, l.at.distance(d) / l.half)).fold(0.0, f64::max);
            let [_, long] = ways.at(d);
            let (here, there) = (air.at(d), air.at(long));
            let rises = ((there.warmth - here.warmth) / 3.0).tanh_det();
            let usual = lerp(here.hides, there.hides, 0.35);
            // Even deserts have some days with cloud, but few.
            let mass = masses(long) - 0.24;
            let climate = (usual + (0.24 * rises + 0.9 * mass) * smoothstep(0.0, 0.4, usual)).clamp(0.0, 0.93);
            let have = mean(0.0);
            // Thickened clouds lose their shape: rather too few of them than flat white ones.
            let wanted = lerp(have, climate, if climate < have { 1.0 } else { 0.95 } * (1.0 - typhoon));
            let (mut low, mut high) = (-0.95, 0.6);
            for _ in 0..12 {
                let middle = 0.5 * (low + high);
                if mean(middle) < wanted {
                    low = middle;
                } else {
                    high = middle;
                }
            }
            0.5 * (low + high)
        })
    }
}

/// Samples along a face for how much more cloud the climate wants, and how far around is looked.
const MORE_RES: usize = 192;
const MORE_M: f64 = 130e3;
const AROUND: usize = 25;
const MASS_M: f64 = 90e3;

/// Below 0 the thin clouds go first and the thickest stay; above 0 thin ones thicken.
fn with_more(thick: f64, more: f64) -> f64 {
    if more < 0.0 {
        ((thick + more) / (1.0 + more)).max(0.0)
    } else {
        1.0 - (1.0 - thick).max(0.0).powf_det(1.0 + 2.5 * more)
    }
}

/// The middle of a cell in a square grid from the top left, -1 to 1, right and up.
fn in_grid(i: usize, n: usize) -> (f64, f64) {
    (((i % n) as f64 + 0.5) / n as f64 * 2.0 - 1.0, 1.0 - ((i / n) as f64 + 0.5) / n as f64 * 2.0)
}

fn nearest(d: DVec3) -> usize {
    let (cells, shares) = corners(LABEL_RES, d);
    cells[(0..4).max_by(|&a, &b| shares[a].total_cmp(&shares[b])).unwrap_or(0)]
}

/// Half a piece's width by the planet's radius: on small planets the weather is smaller too.
fn half_width(km: f64, radius_m: f64) -> f64 {
    (0.5e3 * km / radius_m).clamp(0.12, 0.5)
}

/// So many times more typhoons at once than there would be: a sky with none looks dull.
const LIVELY: u32 = 3;

/// Where storms of that season were as typhoons, at one moment each (`crate::typhoons`), over the
/// sea and far from each other.
fn find_typhoons(air: &Climate, seed: u32) -> Vec<Laid> {
    let kinds: Vec<usize> = (0..PIECES.len()).filter(|&p| PIECES[p].typhoon).collect();
    let mut found: Vec<Laid> = Vec::new();
    for (i, storm) in air.sky.storms(seed, LIVELY).iter().enumerate() {
        let dice = |k: u32| pcg3d(i as u32, k, seed).0 as f64 / u32::MAX as f64;
        let month = match air.when {
            When::Year => (12.0 * dice(3)) as u8 % 12,
            When::Month(m) => m,
        };
        let strong: Vec<DVec3> = storm.points.iter().zip(&storm.wind).filter(|(p, w)| **w >= TYPHOON && air.at(**p).sea).map(|(p, _)| *p).collect();
        // The part of the month that it is a typhoon.
        if storm.month != month || dice(4) >= strong.len() as f64 * EVERY_H / 730.0 {
            continue;
        }
        let at = strong[(dice(1) * strong.len() as f64) as usize % strong.len()];
        if found.iter().any(|o| o.at.distance(at) < 3.0e6 / air.radius_m) {
            continue;
        }
        // Each a different one, as long as there are enough.
        let first = pcg3d(seed, 7, 7).0 as usize;
        let piece = kinds[(first + found.len() * 5) % kinds.len()];
        let half = half_width(PIECES[piece].km, air.radius_m) * lerp(0.8, 1.15, dice(5));
        found.push(Laid::new(piece, at, lerp(-0.5, 0.5, dice(6)), half));
    }
    found
}

/// A covered sky hides so much of the ground on average: thin veils count as cover too.
const HIDES: f64 = 0.7;

/// One cell of the climate.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Air {
    /// m/s, a direction in space.
    pub wind: DVec3,
    /// °C as if at sea level.
    pub warmth: f64,
    /// How much of the ground clouds hide on a usual day.
    hides: f64,
    sea: bool,
}

pub(crate) struct Climate {
    w: usize,
    h: usize,
    air: Vec<Air>,
    pub radius_m: f64,
    when: When,
    sky: Sky,
}

impl Climate {
    pub fn new(world: &World, when: When, amount: f64) -> Self {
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
                if sea(k) {
                    let cold = usual[k / w] - t;
                    let sheet = smoothstep(0.3, 2.5, cold) * smoothstep(4.0, 12.0, t) * (1.0 - smoothstep(0.5, 1.6, moist));
                    cover = lerp(cover.max(0.3), 0.72, sheet);
                }
                Air { wind, warmth, hides: (HIDES * cover * amount).min(1.0), sea: sea(k) }
            })
            .collect();
        Self { w, h, air, radius_m: world.params.tectonics.radius_m, when, sky: crate::typhoons::sky(world) }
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

    pub fn at(&self, d: DVec3) -> Air {
        let mut sum = Air::default();
        for (k, share) in self.around(d) {
            let a = &self.air[k];
            sum.wind += a.wind * share;
            sum.warmth += a.warmth * share;
            sum.sea |= a.sea && share >= 0.25;
            sum.hides += a.hides * share;
        }
        sum
    }
}

pub(crate) fn east_north(d: DVec3) -> (DVec3, DVec3) {
    let east = DVec3::new(-d.y, d.x, 0.0).try_normalize().unwrap_or(DVec3::Y);
    (east, d.cross(east))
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
        // One day has its own weather, so several.
        let days: Vec<Clouds> = (0..5).map(|day| clouds(&world, Weather { day, ..Weather::default() }, 128)).collect();
        assert_eq!(days[0].data, clouds(&world, Weather::default(), 128).data);
        // The mean over many places, driest and wettest quarter of the warm ones.
        let mut warm: Vec<(f32, f64)> = Vec::new();
        let (mut hidden, mut area) = (0.0, 0.0);
        let (w, h) = (world.climate.width, world.climate.height);
        for y in 0..h {
            for x in 0..w {
                let (lat, k) = (lat_of_row(y, h), (y * w + x) as usize);
                let thick = days.iter().map(|c| c.at(dir(lat, lon_of_col(x, w))).0).sum::<f64>() / days.len() as f64;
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
        assert!(dry < 0.12 && wet > 0.25 && wet > 3.0 * dry, "deserts {dry:.2}, rainy lands {wet:.2}");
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
        let air = Climate::new(&world(), When::Month(6), 1.0);
        let storms: Vec<Laid> = (0..12).flat_map(|seed| find_typhoons(&air, seed)).collect();
        assert!(storms.len() > 4, "{} typhoons in twelve skies", storms.len());
        for s in &storms {
            // As in the picture in the north, mirrored in the south.
            assert_eq!(s.right.cross(s.up).dot(s.at) > 0.0, s.at.z > 0.0);
            assert!(air.at(s.at).sea);
        }
    }

    /// Every place has a piece, and no piece is most of the sky.
    #[test]
    fn many_pieces_make_a_sky() {
        let q = Quilt::new(&Climate::new(&world(), When::Month(6), 1.0), 5);
        let mut share = vec![0usize; q.laid.len()];
        for &label in &q.labels {
            assert_ne!(label, NONE);
            share[label as usize] += 1;
        }
        assert!(share.iter().filter(|&&s| s > 0).count() > 40);
        assert!(share.iter().all(|&s| s < q.labels.len() / 10));
    }
}
