//! Which rock the ground is made of, and what can be dug out of it ([`finds`]) and whom it feeds ([`food`]). Rules, sources and
//! what is still open: `docs/design/rocks-and-ores.md`.
//!
//! The rocks aren't stored (the deposits are, with the people): they are worked out from Normal's heights, plates, rivers and climate and
//! the seed, so a seed has the same rocks at every preset.

pub mod finds;
pub mod food;

use crate::alive::society_grid;
use crate::palette::Rgb;
use crate::World;
use glam::DVec3;
use rg_climate::ClimateFields;
use rg_erosion::transient::{old_belts, OLD_BELT_FROM};
use rg_geo::{CubeField, DetMath};
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{bell, fbm, fbm01, lerp, par_map, smoothstep};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Rock {
    /// Mud, sand and gravel that rivers and the sea laid down lately.
    Young,
    Sandstone,
    Limestone,
    Volcanic,
    /// Slate, marble and gneiss of mountain belts, young and old.
    Folded,
    Granite,
    /// The oldest, hardest ground of the continents.
    Shield,
}

impl Rock {
    pub const ALL: [Rock; 7] = [Rock::Young, Rock::Sandstone, Rock::Limestone, Rock::Volcanic, Rock::Folded, Rock::Granite, Rock::Shield];

    pub fn label(self) -> &'static str {
        match self {
            Rock::Young => "Young river and coast sediment",
            Rock::Sandstone => "Sandstone and shale",
            Rock::Limestone => "Limestone, with caves",
            Rock::Volcanic => "Volcanic rock",
            Rock::Folded => "Folded mountain rock",
            Rock::Granite => "Granite",
            Rock::Shield => "Old hard shield",
        }
    }

    /// Near the colours of geologists' maps: pale yellow for the young, blue for limestone, reds for
    /// what came up hot, but softer.
    pub fn colour(self) -> Rgb {
        match self {
            Rock::Young => [244, 233, 178],
            Rock::Sandstone => [217, 178, 116],
            Rock::Limestone => [122, 178, 196],
            Rock::Volcanic => [139, 66, 74],
            Rock::Folded => [126, 144, 98],
            Rock::Granite => [222, 122, 108],
            Rock::Shield => [186, 146, 164],
        }
    }
}

/// Slow noise that bends the layers of rock into domes and basins.
const STREAM_DOMES: u32 = 90;
/// Wobbles, breaks and patches.
const STREAM_DETAIL: u32 = 91;
/// Old lava plains.
const STREAM_LAVA: u32 = 92;

/// How deep the land must be cut for each layer to show, from the top: sandstone and shale, a
/// limestone, sandstone, the main limestone, sandstone, and below everything the shield. In spreads of
/// the noise (about -2 to 2). Own choice, so that the shares come near Earth's (design document).
const LAYERS: [(f64, Rock); 5] = [
    (-0.95, Rock::Sandstone),
    (-0.72, Rock::Limestone),
    (0.05, Rock::Sandstone),
    (0.42, Rock::Limestone),
    (0.80, Rock::Sandstone),
];
/// Ribs of a mountain belt follow each other at about this distance, km.
const RIB_KM: f64 = 120.0;
/// Volcanoes stand about this far behind a trench (the middle of `landmarks::ARC_KM`).
const ARC_KM: f64 = 230.0;
/// The reach of a mountain belt from the border of its plates.
const BELT_KM: [f64; 2] = [350.0, 950.0];

/// The ground of Normal, as the people see it.
struct Ground<'a> {
    height_m: &'a CubeField<f32>,
    hydrology: Option<&'a crate::Hydrology>,
    climate: &'a ClimateFields,
    crust: &'a CubeField<u8>,
    boundary: &'a CubeField<u8>,
    plate_id: &'a CubeField<u16>,
}

impl<'a> Ground<'a> {
    fn of(w: &'a World) -> Self {
        let t = &w.tectonics;
        let own = (&t.crust, &t.boundary, &t.plate_id);
        match &w.normal {
            Some(n) => {
                let (crust, boundary, plate_id) = n.plates.as_ref().map_or(own, |p| (&p.crust, &p.boundary, &p.plate_id));
                Ground { height_m: &n.height_m, hydrology: Some(&n.hydrology), climate: &n.climate, crust, boundary, plate_id }
            }
            None => Ground { height_m: &t.height_m, hydrology: w.hydrology.as_ref(), climate: &w.climate, crust: own.0, boundary: own.1, plate_id: own.2 },
        }
    }
}

/// The rocks of a world: smooth fields from which [`Rocks::at`] reads any place.
pub struct Rocks<'a> {
    ground: Ground<'a>,
    grid: Grid,
    radius_km: f64,
    seed: u64,
    /// Where the ground of a place was made: land the author moved keeps its rocks.
    made_at: Box<dyn Fn(DVec3) -> DVec3 + Send + Sync>,
    /// How deep the land is cut into the stack of layers, in the units of [`LAYERS`].
    cut: CubeField<f32>,
    /// How much a place belongs to a mountain belt of today, and to an old, worn one, 0..1.
    young_belt: CubeField<f32>,
    old_belt: CubeField<f32>,
    /// Across a young belt: distance from the border of its plates, km.
    across_km: CubeField<f32>,
    /// Lava: above 0.5 it covers the ground.
    lava: CubeField<f32>,
    /// Behind a trench, where hot rock rises: 1 in the middle of the arc.
    arc: CubeField<f32>,
    /// Near a rift on land, 0..1.
    rift: CubeField<f32>,
    /// Level of the nearest large river, lake or sea, m, and how far above it young mud reaches.
    water_m: CubeField<f32>,
    mud_m: CubeField<f32>,
    /// Mean height around, m, and highest less lowest within about 80 km.
    mean_m: CubeField<f32>,
    relief_m: CubeField<f32>,
    /// The largest upstream area of a river in the cell, km².
    drainage_km2: Vec<f32>,
}

/// Rivers from this upstream area have a plain of their own, km².
const BIG_RIVER_KM2: f32 = 30_000.0;

impl<'a> Rocks<'a> {
    /// Takes some tenths of a second: keep it while painting.
    pub fn of(world: &'a World) -> Self {
        let ground = Ground::of(world);
        let grid = society_grid();
        let seed = world.params.tectonics.seed;
        let radius_km = world.params.tectonics.radius_m / 1000.0;
        let made_at = world.params.tectonics.by_hand.origins(seed);
        let n = grid.n;
        let home: Vec<DVec3> = grid.dir.iter().map(|&d| made_at(d)).collect();
        let rad = |km: f64| (km / radius_km) as f32;
        let nodes = |keep: &(dyn Fn(usize) -> bool + Sync)| -> Vec<u32> { (0..n as u32).filter(|&a| keep(a as usize)).collect() };

        let height: Vec<f64> = par_map(n, |a| ground.height_m.sample(grid.dir[a]) as f64);
        let continent: Vec<bool> = par_map(n, |a| ground.crust.nearest(grid.dir[a]) == 1);
        let own_plate: Vec<u16> = par_map(n, |a| ground.plate_id.nearest(grid.dir[a]));

        // Borders of plates, by the cell of the grid they fall into.
        let (mut trench, mut colliding, mut rifting) = (BTreeMap::new(), BTreeMap::new(), BTreeMap::new());
        for (k, _, _, _, d) in ground.boundary.iter_samples() {
            let list = match (ground.boundary.data[k], ground.crust.data[k]) {
                (1, 0) => &mut trench,
                (1, _) => &mut colliding,
                (2, 1) => &mut rifting,
                _ => continue,
            };
            list.entry(grid.nearest_node(d) as u32).or_insert(ground.plate_id.data[k]);
        }
        let list = |of: &BTreeMap<u32, u16>| of.keys().copied().collect::<Vec<u32>>();
        let near_trench = grid.nearest_source(&list(&trench), rad(700.0));
        let near_rift = grid.nearest_source(&list(&rifting), rad(500.0));
        // A continent's shelf over a diving plate also counts as colliding: these belong to the trench.
        colliding.retain(|&a, _| near_trench.dist_rad[a as usize] as f64 * radius_km > 250.0);
        let near_collision = grid.nearest_source(&list(&colliding), rad(1200.0));
        let km = |near: &rg_tectonics::grid::Nearest, a: usize| near.dist_rad[a] as f64 * radius_km;
        // Nothing rises on the plate that dives.
        let diving = |a: usize| near_trench.src[a] != u32::MAX && trench[&near_trench.src[a]] == own_plate[a] && !continent[a];

        let sea_floor = nodes(&|a| !continent[a]);
        let near_edge = grid.nearest_source(&sea_floor, std::f32::consts::PI);

        let mean = smooth(&grid, &height.iter().map(|h| h.max(0.0)).collect::<Vec<f64>>(), 3);
        let relief: Vec<f64> = {
            let step = |v: &Vec<[f64; 2]>| -> Vec<[f64; 2]> {
                par_map(n, |a| grid.neighbors(a).iter().fold(v[a], |s, &b| [s[0].min(v[b as usize][0]), s[1].max(v[b as usize][1])]))
            };
            let once = step(&height.iter().map(|h| [h.max(0.0); 2]).collect());
            step(&once).iter().map(|v| v[1] - v[0]).collect()
        };
        let relief = smooth(&grid, &relief, 1);

        let detail = salt(seed, STREAM_DETAIL);
        // Distance to the border that raised the belt.
        let across: Vec<f64> = par_map(n, |a| {
            let behind = if diving(a) { f64::INFINITY } else { km(&near_trench, a) };
            let behind = if near_trench.src[a] == u32::MAX { f64::INFINITY } else { behind };
            let between = if near_collision.src[a] == u32::MAX { f64::INFINITY } else { km(&near_collision, a) };
            behind.min(between).min(2000.0)
        });
        let young_belt = par_map(n, |a| (1.0 - smoothstep(BELT_KM[0], BELT_KM[1], across[a])) * smoothstep(300.0, 1300.0, relief[a]));
        let old_belt = par_map(n, |a| {
            let inland = if continent[a] { km(&near_edge, a) } else { 0.0 };
            let there = smoothstep(OLD_BELT_FROM[0] + 0.03, OLD_BELT_FROM[1] - 0.04, old_belts(seed, home[a]));
            there * smoothstep(0.0, 250.0, inland) * (0.55 + 0.45 * smoothstep(80.0, 500.0, relief[a]))
        });

        // Domes and basins, in spreads of the noise over the land.
        let s_domes = salt(seed, STREAM_DOMES);
        let domes: Vec<f64> = par_map(n, |a| fbm(home[a], s_domes, 3.0, 4, 0.55));
        let land: Vec<usize> = (0..n).filter(|&a| height[a] > 0.0).collect();
        let middle = land.iter().map(|&a| domes[a]).sum::<f64>() / land.len().max(1) as f64;
        let spread = (land.iter().map(|&a| (domes[a] - middle).powi_det(2)).sum::<f64>() / land.len().max(1) as f64).sqrt().max(1e-9);
        let cut = par_map(n, |a| {
            let inland = if continent[a] { km(&near_edge, a) } else { 0.0 };
            // Far inland the cover was thin to begin with; along the coasts it is thick.
            (domes[a] - middle) / spread + 0.55 * smoothstep(300.0, 1500.0, inland) - 0.4
        });

        let s_lava = salt(seed, STREAM_LAVA);
        let lava_noise: Vec<f64> = par_map(n, |a| fbm(home[a], s_lava, 2.6, 4, 0.5));
        // Lava plains are rare: the top fiftieth of the land has them.
        let from = {
            let mut v: Vec<f64> = land.iter().filter(|&&a| continent[a]).map(|&a| lava_noise[a]).collect();
            v.sort_by(f64::total_cmp);
            v.get(v.len() * 49 / 50).copied().unwrap_or(f64::INFINITY)
        };
        let arc = par_map(n, |a| if diving(a) || near_trench.src[a] == u32::MAX { 0.0 } else { bell(km(&near_trench, a) - ARC_KM, 110.0) });
        let rift = par_map(n, |a| if near_rift.src[a] == u32::MAX { 0.0 } else { bell(km(&near_rift, a), 130.0) });
        // Only volcanoes build islands on the floor of the ocean. A strip of it that hangs on a
        // continent is what the diving plate scraped off, and counts as the continent's.
        let near_continent = grid.nearest_source(&nodes(&|a| continent[a]), rad(200.0));
        let lava = par_map(n, |a| {
            if !continent[a] && (near_continent.src[a] == u32::MAX || km(&near_continent, a) > 150.0) {
                return 1.0;
            }
            let d = grid.dir[a];
            let patches = fbm01(d, detail, 11.0, 3);
            let plain = 0.5 + (lava_noise[a] - from) * 6.0;
            let volcanoes = arc[a] * 1.12 * patches;
            let rifts = rift[a] * (0.05 + 0.95 * patches);
            volcanoes.max(rifts).max(plain).clamp(0.0, 1.0)
        });

        let mut drainage_km2 = vec![0.0f32; n];
        let mut lake = vec![false; n];
        if let Some(h) = ground.hydrology {
            for (k, _, _, _, d) in h.drainage_km2.iter_samples() {
                let a = grid.nearest_node(d);
                drainage_km2[a] = drainage_km2[a].max(h.drainage_km2.data[k]);
                lake[a] |= h.lake_depth_m.data.get(k).is_some_and(|&l| l > 2.0);
            }
        }
        let water = nodes(&|a| height[a] <= 0.0 || lake[a] || drainage_km2[a] >= BIG_RIVER_KM2);
        let near_water = grid.nearest_source(&water, rad(260.0));
        // Without water near by, as low as the ground: no mud.
        let level: Vec<f64> = par_map(n, |a| match near_water.src[a] {
            u32::MAX => height[a],
            s => height[s as usize].max(0.0),
        });
        let mud: Vec<f64> = par_map(n, |a| {
            if near_water.src[a] == u32::MAX {
                return -100.0;
            }
            let far = 1.0 - smoothstep(60.0, 260.0, km(&near_water, a));
            let belt = young_belt[a].max(old_belt[a]);
            // Basins that sink keep more of it, and the foot of young mountains gets the most.
            let foot = smoothstep(150.0, 500.0, mean[a] - height[a].max(0.0));
            let basin = smoothstep(0.3, -1.3, cut[a]);
            (42.0 + 130.0 * basin + 100.0 * foot) * far * (1.0 - 0.8 * belt) - 200.0 * smoothstep(250.0, 900.0, relief[a]) - 80.0 * belt - 6.0
        });

        let field = |v: &[f64]| CubeField { res: grid.res, data: grid_to_samples(&grid, v) };
        Rocks {
            radius_km,
            seed,
            made_at: Box::new(made_at),
            cut: field(&cut),
            young_belt: field(&smooth(&grid, &young_belt, 1)),
            old_belt: field(&old_belt),
            across_km: field(&across),
            lava: field(&smooth(&grid, &lava, 1)),
            arc: field(&arc),
            rift: field(&rift),
            water_m: field(&smooth(&grid, &level, 1)),
            mud_m: field(&smooth(&grid, &mud, 1)),
            mean_m: field(&mean),
            relief_m: field(&relief),
            drainage_km2,
            ground,
            grid,
        }
    }

    /// The rock at a place on land. (Below the sea it says what the land beside it would.)
    pub fn at(&self, d: DVec3) -> Rock {
        let detail = salt(self.seed, STREAM_DETAIL);
        let wobble = fbm(d, detail.wrapping_add(1), 38.0, 3, 0.55);
        // Without the corners that straight lines between the samples would give the borders.
        let height = self.ground.height_m.sample_smooth(d);
        // Valleys are cut deeper than the hills beside them.
        let valley = ((self.mean_m.sample(d) as f64 - height) / 900.0).clamp(-0.45, 0.45);

        let lava = self.lava.sample(d) as f64;
        // An island on the ocean floor is all lava; elsewhere valleys cut through it.
        if lava > 0.97 || lava - 0.5 * valley + 0.5 * wobble > 0.5 {
            return Rock::Volcanic;
        }
        let (young, old) = (self.young_belt.sample(d) as f64, self.old_belt.sample(d) as f64);
        if height - self.water_m.sample(d) as f64 + 40.0 * wobble < self.mud_m.sample(d) as f64 {
            return Rock::Young;
        }
        let belt = young.max(old);
        let mut cut = self.cut.sample(d) as f64 + valley + 0.35 * wobble;
        if belt > 0.05 {
            // Kilometres across the belt: from the border of the plates, or from the middle line of an
            // old one. The noise bends the ribs and lets them end.
            let across = if young >= old { self.across_km.sample(d) as f64 } else { 1500.0 * old_belts(self.seed, (self.made_at)(d)) };
            let bent = across / RIB_KM + 1.6 * fbm(d, detail.wrapping_add(2), 9.0, 3, 0.5);
            let rib = (std::f64::consts::TAU * bent).cos_det();
            // Hot rock that never reached the surface, bared since: long bodies in the core.
            let bodies = fbm01(d, detail.wrapping_add(3), 7.0, 2) + 0.16 * (std::f64::consts::TAU * bent / 2.7).cos_det() + 0.25 * wobble;
            if belt > 0.35 && bodies > lerp(0.86, 0.69, belt) {
                return Rock::Granite;
            }
            cut = lerp(cut, cut.max(0.4), belt) + 0.9 * belt + 0.95 * rib * smoothstep(0.05, 0.4, belt) * (1.0 - 0.6 * belt);
        }
        match LAYERS.iter().find(|l| cut < l.0) {
            Some(&(_, rock)) => rock,
            None if belt > 0.3 => Rock::Folded,
            None if fbm01(d, detail.wrapping_add(4), 16.0, 2) + 0.2 * wobble > 0.76 => Rock::Granite,
            None => Rock::Shield,
        }
    }
}

/// Values of the grid's nodes in the order of a `CubeField` (which has the edges twice).
fn grid_to_samples(grid: &Grid, v: &[f64]) -> Vec<f32> {
    let empty = CubeField::<u8>::new(grid.res);
    let places: Vec<DVec3> = empty.iter_samples().map(|s| s.4).collect();
    par_map(places.len(), |k| v[grid.nearest_node(places[k])] as f32)
}

/// Each value mixed with those around it, so many times.
fn smooth(grid: &Grid, v: &[f64], times: usize) -> Vec<f64> {
    (0..times).fold(v.to_vec(), |v, _| {
        par_map(grid.n, |a| {
            let near = grid.neighbors(a);
            0.5 * v[a] + 0.5 * near.iter().map(|&b| v[b as usize]).sum::<f64>() / near.len() as f64
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::small_world;

    #[test]
    fn a_finer_world_has_the_same_rocks() {
        let coarse = small_world();
        let mut p = coarse.params.clone();
        p.tectonics.res = 96;
        let fine = crate::generate(&p);
        assert!(fine.normal.is_some());
        let (a, b) = (Rocks::of(&coarse), Rocks::of(&fine));
        assert!((0..a.grid.n).step_by(7).all(|k| a.at(a.grid.dir[k]) == b.at(a.grid.dir[k])));
    }

    /// Every rock is there, none covers most of the land, and lonely islands are volcanoes.
    #[test]
    fn the_land_has_all_rocks() {
        let w = small_world();
        let r = Rocks::of(&w);
        let mut share = [0.0; 7];
        for a in (0..r.grid.n).filter(|&a| w.tectonics.height_m.sample(r.grid.dir[a]) > 0.0) {
            share[r.at(r.grid.dir[a]) as usize] += r.grid.weight[a] as f64;
        }
        let all: f64 = share.iter().sum();
        assert!(share.iter().all(|s| (0.005..0.5).contains(&(s / all))), "{share:?} of {all}");
    }

    /// Worlds without rivers, and worlds that are all sea.
    #[test]
    fn a_draft_and_a_sea_have_rocks_too() {
        let mut w = small_world();
        w.hydrology = None;
        Rocks::of(&w).at(DVec3::X);
        w.tectonics.height_m.data.fill(-3000.0);
        w.tectonics.crust.data.fill(0);
        Rocks::of(&w).at(DVec3::X);
    }
}
