use rg_geo::DetMath;
use super::*;
use glam::DVec3;
use rg_climate::{ClimateFields, ClimateInput, LatLonGrid, PlanetParams};
use rg_tectonics::util::fbm;
use std::sync::OnceLock;

/// A small made-up planet: noise continents, one round lake, and one river running west along
/// 20° N to the coast or the next sea.
struct Planet {
    height: CubeField<f32>,
    lake: CubeField<f32>,
    climate: ClimateFields,
}

const LAKE_RADIUS: f64 = 0.03;

impl Planet {
    fn get() -> &'static Planet {
        static P: OnceLock<Planet> = OnceLock::new();
        P.get_or_init(|| {
            let height = CubeField::from_fn(160, |d| (fbm(d, 7, 1.6, 5, 0.5) * 6000.0) as f32);
            // The lake: around the highest land in the tropics.
            let centre = height.iter_samples().filter(|s| s.4.z.abs() < 0.4).max_by(|p, q| height.data[p.0].total_cmp(&height.data[q.0])).unwrap().4;
            let lake = CubeField::from_fn(160, |d| if d.distance(centre) < LAKE_RADIUS { 50.0 } else { 0.0 });
            let seen = LatLonGrid::from_cube_field(&height, 180, 90);
            let climate = rg_climate::climate(&PlanetParams::default(), &ClimateInput { height_m: seen, crest_m: None });
            Planet { height, lake, climate }
        })
    }

    fn input(&self) -> SettleInput<'_> {
        SettleInput {
            radius_m: 6_371_000.0,
            height_m: &self.height,
            lake_depth_m: Some(&self.lake),
            drainage_km2: None,
            flow_dir: None,
            mean_runoff_mm: 300.0,
            climate: &self.climate,
            climate_heights: None,
            axial_tilt_deg: 23.44,
        }
    }

    fn settled() -> &'static Society {
        static S: OnceLock<Society> = OnceLock::new();
        S.get_or_init(|| settle(&Planet::get().input(), &SettleParams::default()))
    }
}

/// The id is a pure function of the place and leads back to its own cell, also on cube edges,
/// where samples exist twice.
#[test]
fn ids_depend_only_on_the_place() {
    let grid = Grid::new(SOCIETY_RES);
    for node in (0..grid.n).step_by(37).chain(grid.n - 600..grid.n) {
        let id = SettlementId::at(&grid, grid.dir[node]);
        assert!(id.cell_centre().distance(grid.dir[node]) < 1e-9);
        assert_eq!(SettlementId::at(&grid, id.cell_centre()), id);
    }
    let mut ids: Vec<_> = Planet::settled().settlements.iter().map(|s| s.id).collect();
    assert!(Planet::settled().settlements.iter().all(|s| SettlementId::at(&grid, s.dir) == s.id));
    let n = ids.len();
    ids.sort();
    ids.dedup();
    assert!(n > 500 && ids.len() == n, "{n} settlements, {} different ids", ids.len());
}

#[test]
fn same_input_gives_the_same_society() {
    assert_eq!(settle(&Planet::get().input(), &SettleParams::default()), *Planet::settled());
}

#[test]
fn settlements_stand_on_dry_land_and_ports_on_water() {
    let p = Planet::get();
    let mut sea_ports = 0;
    for s in &Planet::settled().settlements {
        assert!(p.height.sample(s.dir) > 0.0, "{s:?} is in the sea");
        assert!(p.lake.nearest(s.dir) == 0.0, "{s:?} is in the lake");
        if let Some(port) = s.port {
            assert!(port.water.distance(s.dir) < 2.0 * p.height.spacing_rad(), "the port is not next to its water");
            match port.kind {
                PortKind::Sea => {
                    assert!(p.height.sample(port.water) <= 0.0 && port.sea.is_some());
                    sea_ports += 1;
                }
                PortKind::Lake => assert!(p.lake.nearest(port.water) > 0.0),
                PortKind::River => unreachable!("no rivers here"),
            }
        }
    }
    assert!(sea_ports > 100, "{sea_ports} sea ports");
}

/// No two settlements are neighbours, and capitals keep far apart.
#[test]
fn settlements_keep_their_distance() {
    let s = &Planet::settled().settlements;
    let km = |a: &Settlement, b: &Settlement| a.id.cell_centre().distance(b.id.cell_centre()) * 6371.0;
    for (i, a) in s.iter().enumerate() {
        for b in &s[..i] {
            assert!(km(a, b) > 45.0, "{:.0} km between {:?} and {:?}", km(a, b), a.id, b.id);
            assert!(!(a.capital && b.capital) || km(a, b) > 300.0, "{:.0} km between capitals", km(a, b));
        }
    }
}

#[test]
fn density_zero_means_capitals_only() {
    let input = Planet::get().input();
    let at = |settlement_density| settle(&input, &SettleParams { settlement_density, ..Default::default() }).settlements;
    let zero = at(0.0);
    assert!(!zero.is_empty() && zero.iter().all(|s| s.capital));
    let usual = &Planet::settled().settlements;
    let places = |v: &[Settlement]| { let mut p: Vec<_> = v.iter().filter(|s| s.capital).map(|s| s.id).collect(); p.sort(); p };
    assert_eq!(places(&zero), places(usual), "density must not move the capitals");
    // The setting stays live over its range, and doesn't change the largest city.
    let (half, twice) = (at(0.5), at(2.0));
    assert!(zero.len() < half.len() && half.len() < usual.len() && usual.len() < twice.len());
    assert_eq!(half[0].population, twice[0].population);
}

#[test]
fn people_add_up_to_the_target() {
    let grid = Grid::new(SOCIETY_RES);
    let input = Planet::get().input();
    for population in [2.0e7, 3.0e8, 2.0e10] {
        let s = settle(&input, &SettleParams { population: Some(population), ..Default::default() });
        let rural: f64 = s.cells(&grid).map(|c| c.1).sum();
        let towns: f64 = s.settlements.iter().map(|t| t.population as f64).sum();
        assert!(((rural + towns) / population - 1.0).abs() < 1e-5, "{rural} + {towns} for {population}");
        assert_eq!(s.total_population, population);
        // Below the ceiling nobody lives beyond what the land feeds.
        if population < 1.0e9 {
            assert!(s.rural_per_km2.data.iter().zip(&s.capacity_per_km2.data).all(|(d, c)| *d <= c * 1.001));
        }
    }
}

#[test]
fn sizes_follow_rank() {
    let s = &Planet::settled().settlements;
    assert!(s.windows(2).all(|w| w[0].population >= w[1].population && w[0].rank + 1 == w[1].rank));
    let ratio = s[0].population as f64 / s[99].population as f64;
    assert!((ratio / 100f64.powf_det(RANK_SIZE_SLOPE) - 1.0).abs() < 0.01);
    assert!(s.last().unwrap().population as f64 >= MIN_POPULATION - 1.0);
}

/// Good ground beats bad: farmland by a river over the same land without, cold, dry and steep
/// land near zero.
#[test]
fn habitability_orders_known_places() {
    use habitat::{habitability, Cell, Climate};
    use rg_climate::Koppen;
    let h = |koppen, gdd5, moisture, slope, discharge_m3s| {
        let c = Cell { area_km2: 1500.0, land: 1.0, slope, discharge_m3s, ..Cell::default() };
        habitability(&c, &Climate { koppen, gdd5, moisture }, 0.0)
    };
    let plain = h(Koppen::Cfb, 2500.0, 0.8, 0.0, 0.0);
    assert!(plain > 0.7);
    assert!(h(Koppen::Cfb, 2500.0, 0.8, 0.0, 600.0) > plain);
    assert!(h(Koppen::Cfb, 2500.0, 0.8, 0.03, 0.0) < 0.3 * plain);
    assert!(h(Koppen::Dfc, 500.0, 0.8, 0.0, 0.0) < 0.05);
    let desert = h(Koppen::BWh, 6000.0, 0.05, 0.0, 0.0);
    assert!(desert < 0.05);
    assert!(h(Koppen::BWh, 6000.0, 0.05, 0.0, 2000.0) > 0.25, "a great river makes a desert valley liveable");
}

/// A bay is a better harbour than a straight coast, and a straight coast than a headland.
#[test]
fn harbours_need_shelter() {
    let score = |wide_deg: f64| {
        // A wedge of sea `wide_deg` wide, opening north from (0, 0); the point is 40 km inside.
        let height = CubeField::from_fn(320, |d: DVec3| {
            let (x, y) = (d.y, d.z);
            let off_axis = x.atan2_det(y).to_degrees().abs();
            if d.x > 0.5 && off_axis < 0.5 * wide_deg { -100.0 } else { 100.0 }
        });
        let p = Planet::get();
        let input = SettleInput { height_m: &height, lake_depth_m: None, ..p.input() };
        sites::shelter(&input, DVec3::new(1.0, 0.0, 40.0 / 6371.0).normalize())
    };
    let (bay, straight, headland) = (score(60.0), score(180.0), score(270.0));
    assert!(bay > straight + 0.1 && straight > headland + 0.1, "bay {bay:.2}, straight {straight:.2}, headland {headland:.2}");
}

/// One river down the middle of a cube face: from a lake, past a side river, to the sea. Each
/// kind of site is found exactly where it should be.
#[test]
fn rivers_make_the_right_sites() {
    use rg_geo::CubeFace;
    const RES: u32 = 64;
    const MID: u32 = 32;
    let on_face = |d: DVec3| { let (f, u, v) = CubeFace::from_dir(d); (f == CubeFace::PosX).then_some((u, v)) };
    // Land on the upper half of one face, sea elsewhere.
    let height = CubeField::from_fn(RES, |d| if on_face(d).is_some_and(|(u, v)| v > -0.01 && v < 0.9 && u.abs() < 0.9) { 200.0 } else { -500.0f32 });
    let mut drainage = CubeField::<f32>::new(RES);
    let mut lake = CubeField::<f32>::new(RES);
    let mut flow = CubeField::<[f32; 3]>::new(RES);
    let mut set = |i: u32, j: u32, to: (u32, u32), km2: f32| {
        let k = drainage.index(CubeFace::PosX, i, j);
        let (a, b) = (height.sample_dir(CubeFace::PosX, i, j), height.sample_dir(CubeFace::PosX, to.0, to.1));
        drainage.data[k] = km2;
        flow.data[k] = (b - a).normalize().as_vec3().to_array();
    };
    for j in MID..MID + 14 {
        set(MID, j, (MID, j - 1), 50_000.0 - 100.0 * j as f32);
    }
    for i in MID + 1..MID + 6 {
        set(i, MID + 5, (i - 1, MID + 5), 20_000.0); // the side river
    }
    for j in MID + 14..MID + 17 {
        // The lake: water, no flow direction.
        let k = lake.index(CubeFace::PosX, MID, j);
        lake.data[k] = 20.0;
        drainage.data[k] = 44_000.0;
    }
    let input = SettleInput { height_m: &height, lake_depth_m: Some(&lake), drainage_km2: Some(&drainage), flow_dir: Some(&flow), ..Planet::get().input() };
    let grid = Grid::new(SOCIETY_RES);
    let found = sites::find(&input, &grid);
    let at = |i: u32, j: u32| &found.best[grid.nearest_node(height.sample_dir(CubeFace::PosX, i, j))];
    assert_eq!(at(MID, MID).site, Site::RiverMouth);
    assert_eq!(at(MID, MID).port.map(|p| (p.kind, p.sea)), Some((PortKind::Sea, Some(0))));
    assert_eq!(at(MID, MID + 3).site, Site::Riverside);
    assert_eq!(at(MID, MID + 3).port.map(|p| p.kind), Some(PortKind::River));
    assert_eq!(at(MID, MID + 5).site, Site::Confluence);
    assert_eq!(at(MID, MID + 13).site, Site::LakeOutlet);
    assert_eq!(at(MID + 1, MID + 15).site, Site::LakeShore);
    assert_eq!(at(MID + 10, MID + 10).site, Site::Inland);
    assert_eq!(at(MID, MID + 15).pull, 0.0, "no town on the lake");
}

/// An edit changes one town and nothing else.
#[test]
fn towns_by_hand() {
    let (p, before) = (Planet::get(), Planet::settled());
    let grid = Grid::new(SOCIETY_RES);
    let run = |edits: &[HandTown]| settle_by_hand(&p.input(), &SettleParams::default(), edits);
    let town = before.settlements[20];
    let keep = HandTown { id: town.id, instead_of: Some(town.id), at: Some(town.dir), population: None };
    // Pinned: the very same world.
    let same = run(&[keep]);
    assert!(same.society == *before && same.waiting.is_empty() && same.generated == before.settlements);
    // Larger, removed, moved, and a new one.
    let others = |s: &Society, ids: &[SettlementId]| s.settlements.iter().filter(|t| !ids.contains(&t.id)).map(|t| (t.id, t.dir, t.population, t.capital)).collect::<Vec<_>>();
    let big = run(&[HandTown { population: Some(9_000_000), ..keep }]).society;
    assert!(big.settlements[0].id == town.id && big.settlements[0].rank == 1 && big.settlements[0].class == SettlementClass::GreatCity);
    assert_eq!(others(&big, &[town.id]), others(before, &[town.id]));
    assert!((big.total_population - before.total_population - (9_000_000 - town.population) as f64).abs() < 1.0);
    let gone = run(&[HandTown { at: None, ..keep }]);
    assert!(gone.society.settlements.iter().all(|t| t.id != town.id) && gone.generated == before.settlements);
    assert_eq!(others(&gone.society, &[]), others(before, &[town.id]));

    let empty = (0..grid.n).find(|&a| {
        let id = SettlementId(grid.node_sample[a]);
        before.habitability.data[id.index()] > 0.1 && p.height.sample(grid.dir[a]) > 100.0 && before.settlements.iter().all(|t| t.dir.distance(grid.dir[a]) > 0.012)
    });
    let d = grid.dir[empty.unwrap()];
    let new = HandTown { id: SettlementId::at(&grid, d), instead_of: None, at: Some(d), population: None };
    let moved = run(&[HandTown { instead_of: Some(town.id), ..new }]);
    assert_eq!(moved.moved, [(town.id, new.id)]);
    let moved = moved.society;
    let t = moved.settlements.iter().find(|t| t.id == new.id).unwrap();
    assert!(t.dir == d && t.population == town.population && t.capital == town.capital);
    assert_eq!(moved.settlements.len(), before.settlements.len());
    let more = run(&[new]).society;
    assert_eq!(others(&more, &[new.id]), others(before, &[]));
    assert!(more.settlements.iter().any(|t| t.id == new.id && t.population > 500 && !t.capital));
    assert!(more.settlements.windows(2).all(|w| w[0].population >= w[1].population));

    // The generator's town has shifted by a cell: the edit still finds it.
    let beside = SettlementId(grid.node_sample[grid.neighbors(grid.nearest_node(town.id.cell_centre()))[0] as usize]);
    let gone = run(&[HandTown { id: beside, instead_of: Some(beside), at: None, population: None }]);
    assert!(gone.society.settlements.iter().all(|t| t.id != town.id));
    // In the sea, twice in one cell, damaged: they wait, and nothing breaks.
    let sea = grid.dir[(0..grid.n).find(|&a| p.height.sample(grid.dir[a]) < -1000.0).unwrap()];
    let wet = HandTown { id: SettlementId::at(&grid, sea), instead_of: None, at: Some(sea), population: None };
    let broken = HandTown { id: SettlementId(u32::MAX), instead_of: Some(SettlementId(u32::MAX)), at: Some(d), population: None };
    let lost = HandTown { id: wet.id, instead_of: Some(wet.id), at: None, population: None };
    let r = run(&[wet, new, new, broken, lost]);
    assert_eq!(r.waiting, [0, 2, 3, 4]);
    assert_eq!(r.society.settlements.len(), before.settlements.len() + 1);
}
