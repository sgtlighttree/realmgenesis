//! Step 1: where is continental crust and where is oceanic crust?
//!
//! This is deliberately **independent of the plates** (the key lesson of V1: if continents are
//! plate silhouettes they look like Voronoi polygons). Plates are grown later and are told
//! about the crust, never the other way round.
//!
//! The recipe:
//! 1. Scatter a few **continental cores**. Each is a short arc on the sphere (a "spine") that
//!    has a strength. Big cores make continents, weak short ones make microcontinents.
//!    Elongated spines give N-S or E-W continents instead of round blobs.
//! 2. Continentalness `C(x) = max over cores of (strength - distance_to_spine / R0)`, measured
//!    after warping the position with smooth noise (so shapes swirl), plus multi-scale fBm
//!    (coastline detail, bays, offshore islands and island arcs).
//! 3. Choose the threshold so continental crust covers `land_fraction * 1.4` of the sphere
//!    (on Earth continental crust, shelves included, is ~41% against ~29% land).

use rg_geo::DetMath;
use crate::Params;
use crate::grid::Grid;
use crate::rng::Rng;
use crate::util::*;
use glam::DVec3;
use rg_noise::salt;
use std::f64::consts::PI;

pub const STREAM_CRUST: u32 = 10;

/// One continental core: a great-circle arc from `a` to `b` (angular length `len`).
#[derive(Clone, Copy, Debug)]
pub struct Core {
    a: DVec3,
    b: DVec3,
    axis: DVec3,
    len: f64,
    mid: DVec3,
    strength: f64,
}

impl Core {
    fn new(a: DVec3, toward: DVec3, len: f64, strength: f64) -> Core {
        let t = (toward - a * toward.dot(a)).normalize();
        let b = a * len.cos_det() + t * len.sin_det();
        let axis = a.cross(t).normalize(); // normal of the arc's plane
        let mid = (a * (len * 0.5).cos_det() + t * (len * 0.5).sin_det()).normalize();
        Core { a, b, axis, len, mid, strength }
    }

    /// Angular distance from unit vector `p` to this arc.
    fn distance(&self, p: DVec3) -> f64 {
        let s = p.dot(self.axis);
        let q = p - self.axis * s;
        let ql = q.length();
        if ql > 1e-9 {
            let q = q / ql;
            let t = self.a.cross(q).dot(self.axis).atan2_det(self.a.dot(q));
            if (0.0..=self.len).contains(&t) {
                return s.abs().asin_det();
            }
        }
        p.dot(self.a).clamp(-1.0, 1.0).acos_det().min(p.dot(self.b).clamp(-1.0, 1.0).acos_det())
    }
}

pub struct Crust {
    /// True for continental crust.
    pub cont: Vec<bool>,
    /// What landmasses and coasts are measured from (R3): the continental crust in
    /// procedural mode (the coast emerges later), the land mask in strict mode.
    pub land: Vec<bool>,
    /// Strict mode: signed distance to the mask coast, metres (positive on land).
    pub coast_m: Option<Vec<f32>>,
    /// Signed distance to the continental/oceanic boundary in metres: positive inside
    /// continental crust, negative in the ocean.
    pub edge_m: Vec<f32>,
    /// Procedural mode: how far inside the continent the ground is for its height, metres.
    /// See [`inside`].
    pub inside_m: Option<Vec<f32>>,
    /// How "active" the continental margin is, 0 (passive, Atlantic-like) to 1 (Pacific-rim).
    pub activity: Vec<f32>,
}

fn make_cores(p: &Params) -> Vec<Core> {
    let mut rng = Rng::new(p.seed, 1);
    let hint = p.continent_count_hint.max(1) as usize;
    // (strength range, spine length range, count)
    type Class = ((f64, f64), (f64, f64), usize);
    let classes: [Class; 3] = if hint == 1 {
        // One continent, like Pangaea. All the crust grows until it covers its share of the planet,
        // so whatever isn't far weaker would become a continent of its own.
        [((1.2, 1.2), (0.9, 1.5), 1), ((-1.0, -0.7), (0.0, 0.3), 2), ((-1.4, -1.0), (0.0, 0.1), 5)]
    } else {
        [
            ((0.95, 1.45), (0.15, 1.1), hint),        // continents
            ((0.55, 0.85), (0.0, 0.45), hint),        // medium landmasses
            ((0.25, 0.5), (0.0, 0.18), 2 * hint + 2), // microcontinents
        ]
    };
    let mut cores: Vec<Core> = Vec::new();
    for (strength, len, count) in classes {
        for _ in 0..count {
            // Best-candidate sampling: spread cores out, but not perfectly evenly.
            let mut best: Option<(f64, Core)> = None;
            for _ in 0..14 {
                let a = rng.unit_vec();
                let toward = rng.unit_vec();
                let c = Core::new(a, toward, rng.range(len.0, len.1), rng.range(strength.0, strength.1));
                let nearest = cores
                    .iter()
                    .map(|o| {
                        // Weighted: large existing cores repel more strongly.
                        let d = c.mid.dot(o.mid).clamp(-1.0, 1.0).acos_det();
                        d - 0.35 * o.strength - 0.5 * o.len
                    })
                    .fold(f64::MAX, f64::min);
                let score = if cores.is_empty() { 0.0 } else { nearest } + rng.range(0.0, 0.5);
                if best.as_ref().is_none_or(|b| score > b.0) {
                    best = Some((score, c));
                }
            }
            cores.push(best.unwrap().1);
        }
    }
    cores
}

pub fn build(grid: &Grid, p: &Params) -> Crust {
    let value = continentalness(grid, p);
    let cont_target = (p.land_fraction as f64 * 1.4).clamp(0.05, 0.9);
    let thr = solve_threshold(&value, &grid.weight, cont_target);
    let mut cont: Vec<bool> = value.iter().map(|&v| v > thr).collect();

    // Majority filter: removes single-node specks and pinholes.
    let before = cont.clone();
    for a in 0..grid.n {
        let nb = grid.neighbors(a);
        let same = nb.iter().filter(|&&b| before[b as usize] == before[a]).count();
        if same * 3 <= nb.len() {
            cont[a] = !before[a];
        }
    }
    let edge_m = edge_distance(grid, &cont, p.radius_m);

    let inside_m = Some(inside(grid, p, &value, thr, &edge_m));

    // Margin activity: where plate boundaries are encouraged to hug the coast.
    let s_act = salt(p.seed, STREAM_CRUST + 3);
    let activity: Vec<f32> = grid.coarse_field(48, |d| {
        let x = 0.5 + 0.5 * 2.2 * fbm(d, s_act, 1.8, 3, 0.5);
        smoothstep(0.45, 0.85, x) as f32
    });

    Crust { land: cont.clone(), cont, edge_m, inside_m, activity, coast_m: None }
}

/// The land rises from the edge of the continent, and the coast is where it comes out of the sea, some
/// 100 km inside. By the plain distance the coast would run equally far inside everywhere: round bays that
/// meet in sharp capes, like the edge of a doily. The continentalness that made the edge has natural lines
/// at every level, so the ground goes by that.
///
/// Its fine part is weak in some regions and strong in others: Africa has a smooth coast, Southeast Asia
/// a ragged one.
fn inside(grid: &Grid, p: &Params, value: &[f32], thr: f32, edge_m: &[f32]) -> Vec<f32> {
    /// What one unit of continentalness is on the ground: the median 50 to 150 km inside the edge. (It is
    /// the same within 4 % for seeds 1, 7 and 50 on grids of 320 and 512.)
    const UNIT_M: f64 = 1.45e6;
    /// The least and most it may differ from the distance.
    const RANGE: (f64, f64) = (0.2, 4.0);
    /// The fine part in smooth and in ragged regions, against that of the edge.
    const FINE: (f64, f64) = (0.2, 2.5);
    /// The edge has nothing shorter than 100 km. This is added, two octaves of it.
    const FINER: f64 = 2.0 * FINE_PART * 0.6 * 0.6 * 0.6;
    let s = salt(p.seed, STREAM_CRUST + 5);
    par_map(grid.n, |a| {
        let far = edge_m[a] as f64;
        if far <= 0.0 {
            return edge_m[a];
        }
        let d = grid.dir[a];
        let ragged = smoothstep(0.3, 0.7, fbm01(d, s, 2.5, 2));
        let much = FINE.0 * (FINE.1 / FINE.0).powf_det(ragged);
        let more = (much - 1.0) * fine(p, d) + much * FINER * fbm(d, s.wrapping_add(1), 8.0 * FINE_FREQ, 2, 0.6);
        (((value[a] - thr) as f64 + more) * UNIT_M).clamp(RANGE.0 * far, RANGE.1 * far) as f32
    })
}

/// Signed distance to the boundary of `cont`, metres (positive inside).
pub fn edge_distance(grid: &Grid, cont: &[bool], radius_m: f64) -> Vec<f32> {
    let mut edge_nodes: Vec<u32> = Vec::new();
    for a in 0..grid.n {
        if grid.neighbors(a).iter().any(|&b| cont[b as usize] != cont[a]) {
            edge_nodes.push(a as u32);
        }
    }
    let near = grid.nearest_source(&edge_nodes, PI as f32);
    let half_cell = (0.5 * grid.spacing_rad() * radius_m) as f32;
    (0..grid.n)
        .map(|a| {
            let d = near.dist_rad[a] * radius_m as f32 + half_cell;
            if cont[a] { d } else { -d }
        })
        .collect()
}

/// Continentalness: warped distance to the continental cores plus multi-scale noise, per
/// node. Thresholded, it gives the continental crust (procedural) or the land (strict).
pub fn continentalness(grid: &Grid, p: &Params) -> Vec<f32> {
    let cores = make_cores(p);
    let s_warp = salt(p.seed, STREAM_CRUST);
    let s_big = salt(p.seed, STREAM_CRUST + 1);
    const R0: f64 = 0.42; // radians of arc per unit of core strength

    // Coarse part: warped core distance field plus large-scale noise. Smooth, so a 64-cell
    // cube grid interpolated up is plenty.
    let value_coarse = grid.coarse_field(64, |d| {
        let w = warp3(d, s_warp, 1.1, 2) * 0.34 + warp3(d, s_warp.wrapping_add(7), 3.3, 2) * 0.10;
        let q = (d + w).normalize();
        let mut best = -2.0f64;
        for c in &cores {
            let reach = c.len * 0.5 + 1.6;
            if q.dot(c.mid) < reach.min(PI).cos_det() {
                continue;
            }
            let v = c.strength - c.distance(q) / R0;
            if v > best {
                best = v;
            }
        }
        (best + 0.42 * fbm(d, s_big, 1.4, 4, 0.55) + 0.33 * fbm(d, s_big.wrapping_add(50), 5.0, 3, 0.6)) as f32
    });
    // Fine part: coastline-scale detail, evaluated per node.
    par_map(grid.n, |a| value_coarse[a] + fine(p, grid.dir[a]) as f32)
}

const FINE_PART: f64 = 0.2;
const FINE_FREQ: f64 = 14.0;

/// The fine part of the continentalness.
fn fine(p: &Params, d: DVec3) -> f64 {
    FINE_PART * fbm(d, salt(p.seed, STREAM_CRUST + 2), FINE_FREQ, 3, 0.6)
}

/// Strict mode (R3.1b): continental crust = the land plus an offshore margin whose width
/// depends on the coast class (design §2). Passive: shelf + slope, 150–250 km, capped at 0.4
/// of the seaway's half-width so a narrow seaway's ridge stays on oceanic crust. Active: the
/// forearc, up to the trench offset minus 20 km. All widths are distances, never cell counts.
pub fn strict(grid: &Grid, p: &Params, land: &[bool], cls: &crate::coast::Classification) -> Crust {
    use crate::coast::{NONE, margin};
    let r = p.radius_m;
    let landmass_of = cls.landmass_labels(grid, land);
    let coast = crate::coast::coast_nodes(grid, land, &landmass_of);
    let near = grid.nearest_source(&coast, PI as f32);
    let s_w = salt(p.seed, STREAM_CRUST + 4);
    let var = grid.coarse_field(64, |d| fbm01(d, s_w, 3.0, 2) as f32);
    let active_w = crate::fit::TRENCH_OFFSET_M - 20_000.0;
    let cont: Vec<bool> = par_map(grid.n, |a| {
        if land[a] {
            return true;
        }
        let src = near.src[a];
        if src == u32::MAX || landmass_of[src as usize] == NONE {
            return false;
        }
        let d = near.dist_rad[a] as f64 * r;
        let sd = grid.dir[src as usize];
        let width = if cls.margin_at(sd) == margin::ACTIVE {
            active_w
        } else {
            let s = cls.facing_at(grid.dir[a]);
            let half = if s == u32::MAX { f64::INFINITY } else { cls.seaways[s as usize].half_width_m };
            (150_000.0 + 100_000.0 * var[a] as f64).min(0.4 * half)
        };
        d < width
    });
    let edge_m = edge_distance(grid, &cont, r);
    let coast_m = edge_distance(grid, land, r);
    Crust { cont, land: land.to_vec(), edge_m, inside_m: None, activity: vec![0.0; grid.n], coast_m: Some(coast_m) }
}
