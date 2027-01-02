//! Where the coast runs between the cells.
//!
//! The planet knows land and sea per cell (31 km at Normal), and a line that follows the cells is a
//! staircase. Here it is drawn between their centres instead: the share of land nearby, smoothed over
//! three cells, with bends that are small along flat land and larger along mountains. Every centre
//! stays what it is and neighbouring centres stay connected, so rivers still end at the sea and towns
//! stand on land.
//!
//! Lakes get their shores the same way.
//!
//! It only depends on the heights and the place, so every picture, tile and export has the same line.

use glam::DVec3;
use rg_geo::{CubeFace, CubeField};

/// Bends of the line, in shares of land: along flat land and along mountains.
const EVEN: f64 = 0.34;
const RAGGED: f64 = 0.45;
/// The most of a cell's room (see `room`) that the bends take. The rest is left to the test that
/// neighbouring cells stay connected.
const TAKEN: f64 = 0.8;
/// Mean height of the land nearby at which a coast is fully ragged, m.
const HIGH_M: f64 = 200.0;
/// Where land and sea meet crosswise at a corner, the sea wins: the shown heights have always done
/// so, because rivers may leave a cell across its corner.
const CROSSING: f64 = 0.45;
/// The longest bends, in cells, and how many lengths there are, each half the one before. The
/// shortest are 1/85 of a cell, about what a close-up can show.
const LONGEST: f64 = 3.0;
const OCTAVES: u32 = 9;
/// How high each is against the one before.
const GAIN: f64 = 0.65;
const STRETCH: f64 = 2.5;

/// A place seen from the cells around it.
pub(crate) struct Shore {
    /// Above 0 on land, 0 at the coast, below at sea. At most 0.5 either way.
    pub land: f64,
    /// What `land` surely has at the cells' centres nearby, either way.
    pub at_centres: f64,
    /// On land the ground is at least this high, at sea the floor at most, m: half of what the
    /// cells of its kind around it give. Between a high cell and a deep one a smooth surface crosses
    /// 0 far from the coast, or where there is none.
    pub least_m: f64,
    /// How much `own_m` counts, 0 to 1: fully at the coast.
    pub near_coast: f64,
    /// Height by the cells of its own kind only, m. At a cell's centre it is that cell's.
    pub own_m: f64,
}

/// Lakes from a field that is above 0 in them: above 0 in a lake, at most 0.5 either way.
pub fn lake_share(lakes: &CubeField<f32>, dir: DVec3) -> f64 {
    shore(lakes, dir).land
}

/// Whether the shown planet has land there. Ask this, not the sign of a height read between the
/// cells: it puts the coast elsewhere.
pub fn is_land(height_m: &CubeField<f32>, dir: DVec3) -> bool {
    shore(height_m, dir).land > 0.0
}

pub(crate) fn shore(h: &CubeField<f32>, dir: DVec3) -> Shore {
    let (face, u, v) = CubeFace::from_dir(dir);
    let last = h.res as i64;
    let place = |c: f64| {
        let x = ((c + 1.0) * 0.5 * last as f64).clamp(0.0, last as f64);
        let near = x.round();
        (near as i64, x - near)
    };
    let ((i, fx), (j, fy)) = (place(u), place(v));
    let at = |i: i64, j: i64| h.data[h.index(face, i as u32, j as u32)];
    let here = at(i, j) > 0.0;
    // Share of land, its height, and that of the sea, each times its share.
    let around = |(i, fx): (i64, f64), (j, fy): (i64, f64)| {
        let (mut share, mut ground, mut floor, mut same) = (0.0, 0.0, 0.0, true);
        for (b, wy) in weights(j, fy, last).into_iter().enumerate().filter(|(_, w)| *w != 0.0) {
            for (a, wx) in weights(i, fx, last).into_iter().enumerate().filter(|(_, w)| *w != 0.0) {
                let m = at(i + a as i64 - 1, j + b as i64 - 1);
                same &= (m > 0.0) == here;
                if m > 0.0 {
                    share += wx * wy;
                    ground += wx * wy * m as f64;
                } else {
                    floor += wx * wy * m as f64;
                }
            }
        }
        (share.clamp(0.0, 1.0), ground, floor, same)
    };
    let (share, ground, floor, same) = around((i, fx), (j, fy));
    // The four centres around the place, `here` first.
    let (di, dj) = (if fx < 0.0 { i - 1 } else { i + 1 }, if fy < 0.0 { j - 1 } else { j + 1 });
    let (di, dj) = (di.clamp(0, last), dj.clamp(0, last));
    let mix = |a: f64, b: f64, t: f64| a + (b - a) * t.abs();
    // Half the height between the four, where those of the other kind count as 0.
    let half = |land: bool| {
        let own = |i, j| Some(at(i, j) as f64).filter(|&m| (m > 0.0) == land).unwrap_or(0.0);
        0.5 * mix(mix(own(i, j), own(di, j), fx), mix(own(i, dj), own(di, dj), fx), fy)
    };
    if same {
        return Shore { land: if here { 0.5 } else { -0.5 }, at_centres: 0.5 * (1.0 - TAKEN), least_m: half(here), near_coast: 0.0, own_m: 0.0 };
    }
    let mut land = share - 0.5;
    let (side, below, across) = (at(di, j) > 0.0, at(i, dj) > 0.0, at(di, dj) > 0.0);
    if across == here && side == below && side != here {
        let middle = |f: f64| 4.0 * f.abs() * (1.0 - f.abs());
        land -= CROSSING * middle(fx) * middle(fy);
    }
    // How far a cell's middle is from turning: little in narrow places, so the bends are small there.
    let centres = [(i, j), (di, j), (i, dj), (di, dj)].map(|(i, j)| (at(i, j) as f64, around((i, 0.0), (j, 0.0))));
    let [room, side_room, below_room, across_room] = centres.map(|(_, c)| (c.0 - 0.5).abs());
    let room = mix(mix(room, side_room, fx), mix(below_room, across_room, fx), fy);
    let high = smooth((ground / share.max(1e-6) / HIGH_M).clamp(0.0, 1.0));
    // None where it is all land or all sea, as above.
    let near_coast = (8.0 * share.min(1.0 - share)).min(1.0);
    let bends = near_coast * (EVEN + (RAGGED - EVEN) * high).min(TAKEN * room);
    let cells = last as f64 / std::f64::consts::FRAC_PI_2;
    // Noise is seldom near its ends. Stretched, it uses more of the room.
    let noise = STRETCH * rg_noise::roughness(dir * (cells / LONGEST), OCTAVES, GAIN, 0x636f_6173);
    land += bends * noise / (1.0 + noise * noise).sqrt();
    // The mean of the cells of its kind nearby, and what the closest of them differ from theirs. Up to
    // the coast the difference stays the same: one that fades there leaves a dimple at every centre.
    let is_land = land > 0.0;
    let mean = |share: f64, ground: f64, floor: f64| if is_land { ground / share.max(1e-6) } else { floor / (1.0 - share).max(1e-6) };
    let (x, y) = (fx.abs(), fy.abs());
    let (mut differ, mut weight) = (0.0, 0.0);
    for ((m, (share, ground, floor, _)), w) in centres.into_iter().zip([(1.0 - x) * (1.0 - y), x * (1.0 - y), (1.0 - x) * y, x * y]) {
        if (m > 0.0) == is_land {
            differ += w * (m - mean(share, ground, floor));
            weight += w;
        }
    }
    let own_m = mean(share, ground, floor) + differ / weight.max(0.05);
    Shore { land: land.clamp(-0.5, 0.5), at_centres: room * (1.0 - TAKEN), least_m: half(is_land), near_coast, own_m }
}

/// Shares of the cells before, at and after the nearest one, `f` from its centre (-0.5 to 0.5): a
/// quadratic B-spline. At the edge of a face the cell beyond is taken to go on straight, so that on
/// the edge itself only the cells there count, which both faces have.
fn weights(i: i64, f: f64, last: i64) -> [f64; 3] {
    let (before, after) = (0.5 * (0.5 - f) * (0.5 - f), 0.5 * (0.5 + f) * (0.5 + f));
    let here = 0.75 - f * f;
    if i == 0 {
        [0.0, here + 2.0 * before, after - before]
    } else if i == last {
        [before - after, here + 2.0 * after, 0.0]
    } else {
        [before, here, after]
    }
}

fn smooth(t: f64) -> f64 {
    t * t * (3.0 - 2.0 * t)
}
