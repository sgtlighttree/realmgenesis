//! What each spot offers a town: rivers, meetings of rivers, lake outlets, coasts and
//! harbours. Works on the world's own (finer) grid, so towns stand on the real river and coast.

use rg_geo::DetMath;
use crate::{Port, PortKind, SettleInput, Site};
use glam::DVec3;
use rg_geo::CubeField;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{par_map, smoothstep};

/// A river that matters to a town, m³/s: carries boats and turns mills. About the size of the
/// Thames.
pub const TOWN_RIVER: f64 = 50.0;
/// The smallest connected water, km², that counts as a sea (smaller ones are puddles of the
/// height field below 0).
const SEA_MIN_KM2: f64 = 50_000.0;
/// How far waves are assumed to build up, m, when judging shelter; and the step along each ray.
const FETCH_M: f64 = 200_000.0;
const FETCH_STEP_M: f64 = 12_500.0;
const RAYS: usize = 24;

/// One spot of dry land that a town could stand on.
#[derive(Clone, Copy, Debug)]
pub struct Spot {
    pub dir: DVec3,
    pub site: Site,
    /// Multiplies the score of the land around it. 1 = nothing special.
    pub pull: f64,
    pub port: Option<Port>,
    pub harbour: f64,
    pub discharge_m3s: f64,
    pub height_m: f64,
}

impl Default for Spot {
    fn default() -> Self {
        Spot { dir: DVec3::ZERO, site: Site::Inland, pull: 0.0, port: None, harbour: 0.0, discharge_m3s: 0.0, height_m: 0.0 }
    }
}

pub struct Sites {
    /// Best spot of every society node; `pull` 0 = no dry spot there.
    pub best: Vec<Spot>,
    /// Largest discharge in every society node, m³/s.
    pub discharge: Vec<f64>,
    /// Every spot of the world's own grid.
    fine: Grid,
    all: Vec<Spot>,
    /// Köppen class of every society node.
    pub koppen: Vec<u8>,
}

impl Sites {
    /// What a town at `d` would have: the spot there, or a dry one right beside it.
    pub fn near(&self, d: DVec3) -> Option<&Spot> {
        let a = self.fine.nearest_node(d);
        let dry = |a: usize| (self.all[a].pull > 0.0).then_some(&self.all[a]);
        let beside = || self.fine.neighbors(a).iter().filter_map(|&b| dry(b as usize)).min_by(|p, q| p.dir.distance_squared(d).total_cmp(&q.dir.distance_squared(d)));
        dry(a).or_else(beside)
    }
}

/// Find the best spot in every cell of the society grid.
pub fn find(input: &SettleInput, society: &Grid) -> Sites {
    let res = input.drainage_km2.map_or(input.height_m.res, |d| d.res);
    let fine = Grid::new(res);
    let at = |f: &CubeField<f32>, a: usize| {
        if f.res == res { f.data[fine.node_sample[a] as usize] } else { f.nearest(fine.dir[a]) }
    };
    let height = par_map(fine.n, |a| input.height_m.sample(fine.dir[a]) as f64);
    let is_sea = |a: usize| height[a] <= 0.0;
    let lake = par_map(fine.n, |a| !is_sea(a) && input.lake_depth_m.is_some_and(|l| at(l, a) > 0.0));
    let sea_id = seas(&fine, &height, input.radius_m);

    // km² of runoff-weighted area × mm per year → m³/s.
    let to_m3s = input.mean_runoff_mm * 1.0e3 / 3.156e7;
    let flow = par_map(fine.n, |a| if is_sea(a) { 0.0 } else { input.drainage_km2.map_or(0.0, |d| at(d, a) as f64 * to_m3s) });
    // Each node's receiver: the neighbour its flow direction points at.
    let receiver = par_map(fine.n, |a| {
        let Some(f) = input.flow_dir.filter(|_| flow[a] >= TOWN_RIVER) else { return u32::MAX };
        let v = if f.res == res { f.data[fine.node_sample[a] as usize] } else { f.nearest(fine.dir[a]) };
        let v = DVec3::new(v[0] as f64, v[1] as f64, v[2] as f64);
        let ahead = |b: u32| (fine.dir[b as usize] - fine.dir[a]).normalize().dot(v);
        fine.neighbors(a).iter().copied().filter(|&b| ahead(b) > 0.7).max_by(|&p, &q| ahead(p).total_cmp(&ahead(q)).then(q.cmp(&p))).unwrap_or(u32::MAX)
    });
    let shelter = par_map(fine.n, |a| {
        let beside_land = is_sea(a) && fine.neighbors(a).iter().any(|&b| !is_sea(b as usize));
        if beside_land && sea_id[a] != u32::MAX { shelter(input, fine.dir[a]) } else { 0.0 }
    });

    let spots = par_map(fine.n, |a| {
        if is_sea(a) || lake[a] {
            return Spot::default();
        }
        let near = fine.neighbors(a);
        // The most sheltered sea water next door (ties: lowest node, so it is repeatable).
        let sea = near.iter().copied().filter(|&b| sea_id[b as usize] != u32::MAX).max_by(|&p, &q| shelter[p as usize].total_cmp(&shelter[q as usize]).then(q.cmp(&p)));
        let on_lake = near.iter().copied().find(|&b| lake[b as usize]);
        let q = flow[a];
        // 0 below a town river, 1 at a hundred times that.
        let river = if q < TOWN_RIVER { 0.0 } else { 0.3 + 0.7 * ((q / TOWN_RIVER).log10_det() / 2.0).min(1.0) };
        let donors = |b: u32| receiver[b as usize] == a as u32;
        // The largest and second-largest river arriving here.
        let (main_river, side_river) = {
            let (mut first, mut second) = (0.0f64, 0.0f64);
            for &b in near.iter().filter(|&&b| donors(b)) {
                let f = flow[b as usize];
                (first, second) = if f > first { (f, first) } else { (first, second.max(f)) };
            }
            (first, second)
        };
        let out = receiver[a] as usize;
        let mouth = river > 0.0 && out < fine.n && sea_id[out] != u32::MAX;
        // Lakes have no flow direction, so an outlet is a river beside a lake that already
        // carries most of its water (an inflow is the other way round: less than the lake).
        let outlet = river > 0.0 && near.iter().any(|&b| lake[b as usize] && (0.6 * q..=q).contains(&flow[b as usize]));
        let harbour = sea.map_or(0.0, |b| smoothstep(0.5, 0.85, shelter[b as usize]));

        // Bosker & Buringh (2017) on Europe 800–1800: river access raised a place's odds of
        // becoming a city the most, then the sea, far more than good farmland did. The sizes
        // below are our own.
        let mut site = Site::Inland;
        let mut pull = 1.0 + 0.6 * river;
        if river > 0.0 {
            site = Site::Riverside;
        }
        if on_lake.is_some() {
            pull += 0.25;
            site = Site::LakeShore;
        }
        // A brook joining a great river is not a crossroads.
        if side_river >= TOWN_RIVER.max(0.15 * main_river) {
            pull += 0.4;
            site = Site::Confluence;
        }
        if outlet {
            pull += 0.5;
            site = Site::LakeOutlet;
        }
        if sea.is_some() {
            pull += 0.5 + 0.9 * harbour;
            site = if harbour > 0.5 { Site::Harbour } else { Site::Coast };
        }
        if mouth {
            pull += 0.2;
            site = Site::RiverMouth;
        }
        let port = if let Some(b) = sea {
            Some(Port { kind: PortKind::Sea, water: fine.dir[b as usize], sea: Some(sea_id[b as usize]) })
        } else if let Some(b) = on_lake {
            Some(Port { kind: PortKind::Lake, water: fine.dir[b as usize], sea: None })
        } else if q >= 2.0 * TOWN_RIVER {
            Some(Port { kind: PortKind::River, water: fine.dir[a], sea: None })
        } else {
            None
        };
        Spot { dir: fine.dir[a], site, pull, port, harbour, discharge_m3s: if q >= TOWN_RIVER { q } else { 0.0 }, height_m: height[a] }
    });

    let mut best = vec![Spot::default(); society.n];
    let mut discharge = vec![0.0f64; society.n];
    for a in 0..fine.n {
        let s = society.nearest_node(fine.dir[a]);
        discharge[s] = discharge[s].max(flow[a]);
        if spots[a].pull > best[s].pull {
            best[s] = spots[a];
        }
    }
    Sites { best, discharge, fine, all: spots, koppen: Vec::new() }
}

/// Number the seas: connected water, largest first. `u32::MAX` on land and in puddles.
fn seas(grid: &Grid, height: &[f64], radius_m: f64) -> Vec<u32> {
    const NONE: u32 = u32::MAX;
    let mut group = vec![NONE; grid.n];
    let mut areas: Vec<f64> = Vec::new();
    let mut stack = Vec::new();
    for start in 0..grid.n {
        if height[start] > 0.0 || group[start] != NONE {
            continue;
        }
        let id = areas.len() as u32;
        let mut area = 0.0;
        group[start] = id;
        stack.push(start as u32);
        while let Some(a) = stack.pop() {
            area += grid.weight[a as usize] as f64;
            for &b in grid.neighbors(a as usize) {
                if height[b as usize] <= 0.0 && group[b as usize] == NONE {
                    group[b as usize] = id;
                    stack.push(b);
                }
            }
        }
        areas.push(area * 4.0 * std::f64::consts::PI * (radius_m / 1000.0).powi_det(2));
    }
    let mut order: Vec<u32> = (0..areas.len() as u32).collect();
    order.sort_by(|&p, &q| areas[q as usize].total_cmp(&areas[p as usize]).then(p.cmp(&q)));
    let mut number = vec![NONE; areas.len()];
    for (k, &g) in order.iter().enumerate() {
        if areas[g as usize] >= SEA_MIN_KM2 || k == 0 {
            number[g as usize] = k as u32;
        }
    }
    group.iter().map(|&g| if g == NONE { NONE } else { number[g as usize] }).collect()
}

/// How sheltered a point on the water is, 0..1: one minus the mean open distance (fetch) over
/// all directions, relative to 200 km. Waves grow with fetch, so this is the physical reason
/// bays make harbours. A straight coast scores about 0.5, a headland less, a gulf 0.8 or more.
/// It sees shapes down to the grid spacing only: a real harbour is smaller than one cell, so
/// read it as "a coast where harbours are likely".
pub(crate) fn shelter(input: &SettleInput, p: DVec3) -> f64 {
    let east = DVec3::Z.cross(p).normalize_or(DVec3::X);
    let north = p.cross(east);
    let steps = (FETCH_M / FETCH_STEP_M) as usize;
    let mut open = 0.0;
    for r in 0..RAYS {
        let (s, c) = (std::f64::consts::TAU * r as f64 / RAYS as f64).sin_cos_det();
        let heading = east * c + north * s;
        let blocked = (1..=steps).find(|&k| {
            let (s, c) = (k as f64 * FETCH_STEP_M / input.radius_m).sin_cos_det();
            input.height_m.sample(p * c + heading * s) > 0.0
        });
        open += blocked.unwrap_or(steps) as f64 / steps as f64;
    }
    1.0 - open / RAYS as f64
}
