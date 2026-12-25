//! The land as travellers find it: where a road can stand in each cell, and how many seconds
//! each step takes. Whole seconds, so searches order their work the same on every machine.

use rg_geo::DetMath;
use crate::{RoutesInput, TownAt};
use glam::DVec3;
use rg_climate::Koppen;
use rg_realms::RiverStretch;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{fbm, par_map};
use std::collections::BTreeMap;

pub const NO_WAY: u32 = u32::MAX;
/// Rivers below this are waded without a pause, m³/s.
pub const SMALL_RIVER: f32 = 50.0;
/// Rivers above this have no bridge, m³/s. Our estimate.
pub const WIDE_RIVER: f32 = 2000.0;
/// Hours lost at a bridge or ford, and at a ferry. Our estimates.
const BRIDGE_H: f64 = 1.0;
const FERRY_H: f64 = 3.0;
/// How much slower one gets over an ice sheet: only towns on it have a road at all.
const ICE_SHEET: f32 = 4.0;
/// Points per side looked at in each cell for a dry place.
const SUB: i32 = 5;
/// The ground is looked at this often along a way, km.
const LOOK_KM: f64 = 4.0;

pub struct Land<'a> {
    pub grid: &'a Grid,
    input: &'a RoutesInput<'a>,
    pub radius_km: f64,
    /// Where a road stands in each cell: in its town, or at a dry place near the middle.
    /// `None` = no road can.
    pub at: Vec<Option<DVec3>>,
    /// Seconds on a road along each entry of `grid.adj`, equal in both directions.
    pub road_s: Vec<u32>,
    /// How much slower than in easy country, per cell.
    hardship: Vec<f32>,
    /// Around 1: see [`Land::effort`].
    luck: Vec<f32>,
    /// The rivers in and next to each cell that has any.
    rivers: BTreeMap<u32, Vec<RiverStretch>>,
    has_river: Vec<bool>,
}

/// A river met on the way.
#[derive(Clone, Copy, Debug)]
pub struct Met {
    /// Part of the way, 0..1.
    pub t: f64,
    pub discharge_m3s: f32,
    /// To the river's left bank, looking downstream.
    pub to_left: bool,
}

impl<'a> Land<'a> {
    pub fn new(input: &'a RoutesInput<'a>, grid: &'a Grid, towns: &[TownAt]) -> Self {
        let mut land = Land { grid, input, radius_km: input.radius_m / 1000.0, at: Vec::new(), road_s: Vec::new(), hardship: Vec::new(), luck: Vec::new(), has_river: Vec::new(), rivers: rivers(input, grid) };
        land.has_river = vec![false; grid.n];
        for &a in land.rivers.keys() {
            land.has_river[a as usize] = true;
        }
        land.hardship = par_map(grid.n, |a| land.hardship_of(grid.dir[a]));
        land.at = par_map(grid.n, |a| land.place_in(a));
        // The smallest first, so that the largest town of a cell stays.
        for t in towns.iter().rev() {
            land.at[grid.nearest_node(t.dir)] = Some(t.dir);
        }
        land.luck = par_map(grid.n, |a| if land.at[a].is_some() { (1.3 * fbm(grid.dir[a], 0x4F0A_D5E1, 90.0, 3, 0.6)).exp_det() as f32 } else { 1.0 });
        let steps = par_map(grid.n, |a| {
            // Every way once, from its lower cell.
            let step = |&b: &u32| {
                let hours = if a < b as usize { land.at[a].zip(land.at[b as usize]).and_then(|(p, q)| land.effort(p, q)) } else { None };
                hours.map_or(NO_WAY, |h| (h * 3600.0).round() as u32)
            };
            grid.neighbors(a).iter().map(step).collect::<Vec<_>>()
        });
        land.road_s = steps.into_iter().flatten().collect();
        mirror(grid, &mut land.road_s);
        land
    }

    pub fn is_dry(&self, d: DVec3) -> bool {
        self.dry_height(d).is_some()
    }

    /// Metres above the sea; `None` on water.
    fn dry_height(&self, d: DVec3) -> Option<f64> {
        let dry = rg_terrain::is_land(self.input.height_m, d) && self.input.lake_depth_m.is_none_or(|l| rg_terrain::lake_share(l, d) <= 0.0);
        dry.then(|| self.height(d).max(0.0))
    }

    pub fn height(&self, d: DVec3) -> f64 {
        self.input.height_m.sample(d) as f64
    }

    fn koppen(&self, d: DVec3) -> Option<Koppen> {
        let k = &self.input.climate.koppen;
        let (x, y) = cell_of(k.width, k.height, d);
        Koppen::from_u8(*k.get(x, y))
    }

    /// A dry place in cell `a`: not far from the middle, and rather in the valley than on the hill.
    fn place_in(&self, a: usize) -> Option<DVec3> {
        let d = self.grid.dir[a];
        // No road over an ice sheet. And in the deep sea there is no need to look around.
        if self.hardship[a] >= ICE_SHEET || self.input.height_m.nearest(d) < -1500.0 {
            return None;
        }
        let (east, north) = tangents(d);
        let step = self.grid.spacing_rad() / SUB as f64;
        let mut best: Option<(f64, DVec3)> = None;
        for k in 0..SUB * SUB {
            let (x, y) = ((k % SUB - SUB / 2) as f64 * step, (k / SUB - SUB / 2) as f64 * step);
            let p = (d + east * x + north * y).normalize();
            let Some(h) = self.dry_height(p) else { continue };
            let score = h + 300.0 * x.hypot_det(y) / self.grid.spacing_rad();
            if best.is_none_or(|b| score < b.0) {
                best = Some((score, p));
            }
        }
        best.map(|b| b.1)
    }

    /// Hours on a road straight from `p` to `q`, both directions averaged, without what rivers
    /// cost. `None` if there is water in the way.
    pub fn road_h(&self, p: DVec3, q: DVec3) -> Option<f64> {
        let km = p.distance(q) * self.radius_km;
        let n = (km / LOOK_KM).ceil().max(1.0) as usize;
        let mut hours = 0.0;
        let mut before = self.height(p);
        for k in 1..=n {
            let d = p.lerp(q, k as f64 / n as f64).normalize();
            // The ends are towns, or were found dry.
            let h = if k < n { self.dry_height(d)? } else { self.height(d) };
            hours += walk_h((h - before).abs(), km / n as f64) * self.hardship[self.grid.nearest_node(d)] as f64;
            before = h;
        }
        Some(hours)
    }

    /// Hours as the builders of a road see them. A little luck in the ground keeps roads over
    /// plains from being ruled lines along the grid.
    pub fn effort(&self, p: DVec3, q: DVec3) -> Option<f64> {
        let luck = |d: DVec3| self.luck[self.grid.nearest_node(d)] as f64;
        let rivers: f64 = without_returns(self.rivers_met(p, q), 1.0).iter().map(|m| crossing_h(m.discharge_m3s)).sum();
        Some((self.road_h(p, q)? + rivers) * 0.5 * (luck(p) + luck(q)))
    }

    /// How much slower than in easy country. Our estimates, as in `rg-settle`.
    fn hardship_of(&self, d: DVec3) -> f32 {
        match self.koppen(d) {
            Some(Koppen::EF) => ICE_SHEET,
            Some(Koppen::BWh | Koppen::BWk | Koppen::ET | Koppen::Af) => 1.6,
            _ => 1.0,
        }
    }

    /// Every place where the straight way from `p` to `q` crosses a river, in order.
    pub fn rivers_met(&self, p: DVec3, q: DVec3) -> Vec<Met> {
        let steps = (2.0 * p.distance(q) / self.grid.spacing_rad()).ceil().max(1.0) as usize;
        let mut cells: Vec<usize> = (0..=steps).map(|k| self.grid.nearest_node(p.lerp(q, k as f64 / steps as f64).normalize())).collect();
        cells.dedup();
        cells.retain(|&a| self.has_river[a]);
        let mut met: Vec<Met> = cells.iter().filter_map(|&a| self.rivers.get(&(a as u32))).flatten().filter_map(|r| crossing(p, q, r)).collect();
        met.sort_by(|a, b| a.t.total_cmp(&b.t));
        met.dedup_by(|a, b| a.t == b.t); // one stretch, listed in two cells
        met
    }
}

/// Give every way (entries of `grid.adj`) in the direction to the lower cell the value it has in the other.
pub fn mirror(grid: &Grid, value: &mut [u32]) {
    for a in 0..grid.n {
        for e in grid.adj_start[a] as usize..grid.adj_start[a + 1] as usize {
            let b = grid.adj[e] as usize;
            if b < a {
                let back = grid.neighbors(b).iter().position(|&c| c as usize == a).expect("neighbours of each other");
                value[e] = value[grid.adj_start[b] as usize + back];
            }
        }
    }
}

/// Leave out crossings of one river that undo each other, when they are at most `apart` from
/// each other: over it and back again. It is the same river when it carries about the same water.
pub fn without_returns(met: Vec<Met>, apart: f64) -> Vec<Met> {
    let mut out: Vec<Met> = Vec::new();
    for m in met {
        match out.last() {
            Some(l) if m.t - l.t <= apart && m.to_left != l.to_left && (m.discharge_m3s / l.discharge_m3s).ln_det().abs() < 0.15 => _ = out.pop(),
            _ => out.push(m),
        }
    }
    out
}

/// About 2 cm, in no special direction. Roads often turn exactly on a river: both keep to the
/// lowest ground. With all roads moved by this, no point of a road is ever on a river, so of the
/// two pieces that meet there exactly one crosses it, or none, or both.
const ASIDE: DVec3 = DVec3::new(3.1e-9, -1.7e-9, 2.3e-9);

/// Where the way `p`-`q` crosses this stretch of river. All in one half of the globe.
pub fn crossing(p: DVec3, q: DVec3, r: &RiverStretch) -> Option<Met> {
    let (p, q) = (p + ASIDE, q + ASIDE);
    // The sides of the planes through the planet's centre. A point shared by two pieces gives the
    // same number for both, so the pieces agree about it.
    let river = r.from.cross(r.to);
    let (at_p, at_q) = (p.dot(river), q.dot(river));
    let way = p.cross(q);
    if (at_p > 0.0) == (at_q > 0.0) || (r.from.dot(way) > 0.0) == (r.to.dot(way) > 0.0) {
        return None;
    }
    Some(Met { t: at_p / (at_p - at_q), discharge_m3s: r.discharge_m3s, to_left: at_q > 0.0 })
}

/// Hours lost at a river.
pub fn crossing_h(discharge_m3s: f32) -> f64 {
    if discharge_m3s > WIDE_RIVER { FERRY_H } else { BRIDGE_H }
}

/// Hours for `km` with a rise or fall of `rise_m`: Tobler's hiking function (Tobler 1993),
/// 6·exp(−3.5·|slope + 0.05|) km/h, mean of both directions. On the flat 5 km/h: a day's
/// journey of 30 km takes 6 hours. Ground looked at every 4 km still hides ups and downs, so
/// the slope is doubled (our estimate).
pub fn walk_h(rise_m: f64, km: f64) -> f64 {
    if km <= 0.0 {
        return 0.0;
    }
    let slope = 2.0 * rise_m / (km * 1000.0);
    let hours = |s: f64| km / (6.0 * (-3.5 * (s + 0.05).abs()).exp_det());
    0.5 * (hours(slope) + hours(-slope))
}

pub fn tangents(d: DVec3) -> (DVec3, DVec3) {
    let east = DVec3::Z.cross(d).normalize_or(DVec3::X);
    (east, d.cross(east))
}

/// Column and row of a place on a latitude/longitude grid.
pub fn cell_of(width: u32, height: u32, d: DVec3) -> (u32, u32) {
    let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin_det(), d.y.atan2_det(d.x));
    let x = ((lon / std::f64::consts::TAU + 0.5) * width as f64) as u32 % width;
    let y = (((0.5 - lat / std::f64::consts::PI) * height as f64) as u32).min(height - 1);
    (x, y)
}

fn rivers(input: &RoutesInput, grid: &Grid) -> BTreeMap<u32, Vec<RiverStretch>> {
    let mut lines = BTreeMap::<u32, Vec<RiverStretch>>::new();
    for r in input.rivers.iter().filter(|r| r.discharge_m3s >= SMALL_RIVER) {
        // Small steps, so that no cell is missed.
        let steps = (8.0 * r.from.distance(r.to) / grid.spacing_rad()).ceil().max(1.0) as usize;
        for k in 0..=steps {
            let a = grid.nearest_node(r.from.lerp(r.to, k as f64 / steps as f64).normalize());
            // In the cells around it too: then a way that is looked at every half cell misses none.
            for &a in grid.neighbors(a).iter().chain([&(a as u32)]) {
                let here = lines.entry(a).or_default();
                if here.last() != Some(r) {
                    here.push(*r);
                }
            }
        }
    }
    lines
}
