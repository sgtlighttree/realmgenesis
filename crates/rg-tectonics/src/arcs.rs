//! Island arcs in the open ocean (the Marianas, Tonga, the Aleutians, the South Sandwich
//! Islands): small oceanic plates shaped like a crescent. The sea floor outside dives under the
//! round side, which gives a curved trench with a chain of volcanoes behind it. The straight
//! side slides past the plate behind it, without relief.
//!
//! On Earth such arcs are bent towards the ocean they consume, a few hundred to about 2000 km
//! in radius. The numbers below stay inside that range; how many a world gets is our choice.

use rg_geo::DetMath;
use crate::grid::{Grid, Nearest};
use crate::rng::Rng;
use crate::util::{fbm, smoothstep};
use glam::DVec3;
use std::f64::consts::PI;

const STREAM_ARCS: u64 = 67;
/// Arcs on a world with Earth's share of ocean and of active coast.
const EARTH_COUNT: f64 = 6.0;
/// Room an arc needs: to the nearest continent's coast, and to other plate borders.
const CLEAR_OF_COAST_M: f64 = 450_000.0;
const CLEAR_OF_BORDERS_M: f64 = 200_000.0;
/// From the trench to the straight side: room for the volcanoes and the basin behind them.
const MIN_WIDTH_M: f64 = 400_000.0;
/// The largest arc, as an angle (only small planets get there).
const MAX_RADIUS: f64 = 0.5;

/// One arc plate, as angles (radians) on the sphere.
#[derive(Clone, Debug)]
pub struct Arc {
    centre: DVec3,
    /// Tangents at the centre: towards the middle of the trench, and along the straight side.
    out: DVec3,
    side: DVec3,
    radius: f64,
    /// Half the angle the trench spans, seen from the centre.
    half: f64,
    salt: u32,
}

/// Where a point lies relative to an arc.
struct Place {
    /// Beyond the trench line (> 0) or inside it (< 0), radians.
    past_rim: f64,
    /// Beyond the straight side, towards the trench (> 0), radians.
    past_chord: f64,
    /// 0 at the middle of the trench, 1 at its tips.
    along: f64,
}

impl Arc {
    fn place(&self, d: DVec3) -> Place {
        let from = d.dot(self.centre).clamp(-1.0, 1.0).acos_det();
        let t = d - self.centre * d.dot(self.centre);
        let (x, y) = (t.dot(self.out), t.dot(self.side));
        let turn = y.atan2_det(x);
        // A gently uneven line; a perfect circle would look drawn with a compass.
        let radius = self.radius * (1.0 + 0.12 * fbm(d, self.salt, 5.0, 3, 0.5));
        Place { past_rim: from - radius, past_chord: from * turn.cos_det() - self.radius * self.half.cos_det(), along: turn.abs() / self.half }
    }

    pub fn contains(&self, d: DVec3) -> bool {
        // The dot product is a cheap test that settles nearly every point.
        if d.dot(self.centre) < (self.radius * 1.3).cos_det() {
            return false;
        }
        let p = self.place(d);
        p.past_rim < 0.0 && p.past_chord > 0.0
    }

    /// How far `d` lies beyond the straight side, towards the trench, radians.
    pub fn past_chord(&self, d: DVec3) -> f64 {
        self.place(d).past_chord
    }

    /// How strong the trench is at a border point `d`: 1 along most of the round side, fading
    /// to 0 at its tips; `None` on the straight side.
    pub fn trench(&self, d: DVec3) -> Option<f64> {
        let p = self.place(d);
        let fade = 1.0 - smoothstep(0.6, 0.95, p.along);
        (p.past_rim.abs() < p.past_chord.abs() && fade > 0.02).then_some(fade)
    }

    /// Points around the arc that must lie in free open ocean.
    fn outline(&self) -> Vec<DVec3> {
        let at = |r: f64, turn: f64| self.centre * r.cos_det() + (self.out * turn.cos_det() + self.side * turn.sin_det()) * r.sin_det();
        (-4..=4).map(|k| at(self.radius * 1.12, self.half * k as f64 / 4.0)).chain((-2..=2).map(|k| at(self.radius * self.half.cos_det(), 0.0) + self.side * (self.radius * self.half.sin_det() * k as f64 / 2.0)).map(|p| p.normalize())).collect()
    }
}

/// Choose the arcs, on the fixed classification grid so they are the same at every resolution.
/// Each lies within one plate's ocean , bent away from the nearest continent.
pub fn choose(grid: &Grid, radius_m: f64, seed: u64, active_share: f64, plate_of: &[u16], land: &Nearest) -> Vec<Arc> {
    let border: Vec<u32> = (0..grid.n as u32)
        .filter(|&a| grid.neighbors(a as usize).iter().any(|&b| plate_of[b as usize] != plate_of[a as usize]))
        .collect();
    let to_border = grid.nearest_source(&border, PI as f32);
    let open: f64 = (0..grid.n).filter(|&a| land.dist_rad[a] as f64 * radius_m > CLEAR_OF_COAST_M).map(|a| grid.weight[a] as f64).sum();
    let count = (EARTH_COUNT * (open / 0.45).min(1.6) * (active_share / 0.25).min(1.6)).round() as usize;

    let mut rng = Rng::new(seed, STREAM_ARCS);
    let mut arcs: Vec<Arc> = Vec::new();
    for tries in 0..4000 {
        if arcs.len() >= count {
            break;
        }
        // Large arcs first; later tries settle for smaller ones, which fit in more places.
        let shrink = 1.0 - 0.35 * tries as f64 / 4000.0;
        let centre = rng.unit_vec();
        let radius = rng.range(1_100_000.0, 2_300_000.0) * shrink / radius_m;
        let radius = radius.min(MAX_RADIUS);
        let widest = 78f64.to_radians();
        let narrowest = (1.0 - MIN_WIDTH_M / (radius * radius_m)).clamp(-1.0, 1.0).acos_det().clamp(42f64.to_radians(), widest);
        let half = rng.range(narrowest, widest);
        let bend = rng.range(-0.9, 0.9);
        let node = grid.nearest_node(centre);
        if land.src[node] == u32::MAX {
            continue;
        }
        let away = centre - grid.dir[land.src[node] as usize];
        let t = (away - centre * away.dot(centre)).normalize_or_zero();
        if t == DVec3::ZERO {
            continue;
        }
        let s = centre.cross(t);
        let out = t * f64::cos_det(bend) + s * f64::sin_det(bend);
        let arc = Arc { centre, out, side: centre.cross(out), radius, half, salt: rg_noise::salt(seed, STREAM_ARCS as u32 + arcs.len() as u32) };
        let home = plate_of[grid.nearest_node(arc.outline()[4])];
        let clear = |a: usize| {
            plate_of[a] == home && land.dist_rad[a] as f64 * radius_m > CLEAR_OF_COAST_M && to_border.dist_rad[a] as f64 * radius_m > CLEAR_OF_BORDERS_M
        };
        // The outline settles most tries cheaply; then every node inside is looked at.
        let free = arc.outline().iter().all(|&p| clear(grid.nearest_node(p))) && (0..grid.n).all(|a| !arc.contains(grid.dir[a]) || clear(a));
        let apart = arcs.iter().all(|o| o.centre.angle_between(centre) > (o.radius + radius) * 1.15);
        if free && apart {
            arcs.push(arc);
        }
    }
    arcs
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_crescent_with_a_trench_on_its_round_side() {
        let arc = Arc { centre: DVec3::Z, out: DVec3::X, side: DVec3::Y, radius: 0.2, half: 1.0, salt: 1 };
        let at = |r: f64, turn: f64| DVec3::new(r.sin_det() * turn.cos_det(), r.sin_det() * turn.sin_det(), r.cos_det());
        assert!(arc.contains(at(0.16, 0.0)));
        assert!(!arc.contains(at(0.24, 0.0)), "outside the trench");
        assert!(!arc.contains(at(0.05, 0.0)) && !arc.contains(at(0.15, 3.0)), "behind the straight side");
        assert!(arc.past_chord(at(0.2, 0.0)) > 0.05 && arc.past_chord(at(0.05, 0.0)) < 0.0);
        assert!(arc.trench(at(0.2, 0.0)).unwrap() > 0.99);
        assert!(arc.trench(at(0.2, 0.8)).unwrap() < 0.6, "fades towards the tips");
        assert!(arc.trench(at(0.2 * 1f64.cos_det(), 0.0)).is_none(), "no trench on the straight side");
    }
}
