//! Villages that the world only knows as "so many people on each square kilometre".

use super::{tile_at, Site, Style};
use crate::land::{Climate, Dice, Land};
use crate::Frame;
use glam::{DVec2, DVec3};
use rg_geo::{DetMath, TileId};

/// A square of this level (2.4 km on an Earth) has one village at most.
pub const VILLAGE_LEVEL: u8 = 12;

/// The village of one square, if there is one: a small [`Site`] for [`super::Town::new`]. `rural` says
/// how many people live on a square kilometre outside the towns there; `taken` where no village may
/// stand (near towns: keep their fields' width away). The same square always gives the same one, and
/// its neighbours' roads lead to it.
pub fn village(square: TileId, radius_m: f64, seed: u64, style: Style, rural: &dyn Fn(DVec3) -> f64, land: &dyn Land, taken: &dyn Fn(DVec3) -> bool) -> Option<Site> {
    let Site { middle, people, seed, .. } = village_site(square, radius_m, seed, style, rural, land, taken)?;
    let frame = Frame::new(middle, radius_m);
    // Roads to the nearest neighbours, at most three, and not two the same way.
    let around = Frame::of_tile(square, radius_m);
    let size = radius_m * std::f64::consts::FRAC_PI_2 / (1u64 << VILLAGE_LEVEL) as f64;
    let mut others: Vec<DVec2> = (0..9)
        .filter(|k| *k != 4)
        .map(|k| tile_at(around.dir(DVec2::new((k % 3) as f64 - 1.0, (k / 3) as f64 - 1.0) * size), VILLAGE_LEVEL))
        .filter(|t| *t != square)
        .filter_map(|t| Some(frame.at(place(t, radius_m, seed_of_world(seed, square), rural, land, taken)?.0)))
        .collect();
    others.sort_by(|a, b| a.length_squared().total_cmp(&b.length_squared()));
    let mut ways: Vec<DVec2> = Vec::new();
    for o in others {
        let way = o.normalize_or(DVec2::Y);
        if ways.len() < 3 && ways.iter().all(|w| w.dot(way) < 0.5) {
            ways.push(way);
        }
    }
    let roads = ways.iter().map(|w| w.x.atan2_det(w.y)).collect();
    Some(Site { middle, radius_m, seed, people, style, roads, walls: false, capital: false, share: super::usual_share(style) })
}

/// The same without its roads, for those who lay the roads between the villages themselves.
pub fn village_site(square: TileId, radius_m: f64, seed: u64, style: Style, rural: &dyn Fn(DVec3) -> f64, land: &dyn Land, taken: &dyn Fn(DVec3) -> bool) -> Option<Site> {
    let (middle, people, seed) = place(square, radius_m, seed, rural, land, taken)?;
    Some(Site { middle, radius_m, seed, people, style, roads: Vec::new(), walls: false, capital: false, share: super::usual_share(style) })
}

fn own_seed(square: TileId) -> u64 {
    (square.x as u64) << 32 | (square.y as u64) << 4 | square.face as u64
}

/// [`place`] mixes the square into the seed; this takes it out again.
fn seed_of_world(seed: u64, square: TileId) -> u64 {
    seed ^ own_seed(square)
}

/// Where it stands, how many live there, and its seed.
fn place(square: TileId, radius_m: f64, seed: u64, rural: &dyn Fn(DVec3) -> f64, land: &dyn Land, taken: &dyn Fn(DVec3) -> bool) -> Option<(DVec3, u32, u64)> {
    let own = seed ^ own_seed(square);
    let mut dice = Dice::new(own, 0x5111a);
    let frame = Frame::of_tile(square, radius_m);
    let (u0, v0, u1, _) = square.uv_bounds();
    let side = square.face.uv_to_dir(u0, v0).distance(square.face.uv_to_dir(u1, v0)) * radius_m;
    let here = rural(frame.up).max(0.0) * side * side / 1e6;
    // Villages have 60 to 450 people; where fewer live, only some squares have one.
    let usual = dice.between(90.0, 260.0);
    let people = if here > usual { here.min(450.0) * dice.between(0.7, 1.0) } else { usual };
    if dice.roll() * usual > here {
        return None;
    }
    // Of a dozen spots the one a farmer would choose: even, dry, water not far.
    let mut best: Option<(f64, DVec3)> = None;
    for _ in 0..12 {
        let p = DVec2::new(dice.between(-0.27, 0.27), dice.between(-0.27, 0.27)) * side;
        let ring = |r: f64| (0..8).map(move |k| (k as f64 * 0.785).sin_cos_det()).map(move |(s, c)| frame.dir(p + DVec2::new(c, s) * r));
        let d = frame.dir(p);
        if land.water(d) || taken(d) || ring(60.0).any(|q| land.water(q)) || matches!(land.climate(d), Climate::Bare) {
            continue;
        }
        let h = land.height_m(d);
        let steep = ring(90.0).map(|q| (land.height_m(q) - h).abs()).fold(0.0, f64::max) / 90.0;
        let water = ring(190.0).any(|q| land.water(q));
        let score = steep * 10.0 + 0.5 * land.woods(d) as f64 - if water { 0.6 } else { 0.0 };
        if steep < 0.2 && best.is_none_or(|b| score < b.0) {
            best = Some((score, d));
        }
    }
    best.map(|(_, d)| (d, people as u32, own))
}
