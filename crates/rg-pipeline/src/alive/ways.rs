//! Roads and sea routes between the towns of a world.

use super::AliveParams;
use crate::World;
use rg_realms::{Realms, RiverStretch, WayOfLife};
use glam::Vec3;
use rg_routes::{Routes, RoutesInput, TownAt};
use rg_world::{Chunk, ChunkKind};
use serde::{Deserialize, Serialize};
use rg_settle::{PortKind, Society, TechLevel};

/// Lay the roads. Like the towns, always on Normal's ground.
pub(super) fn lay(w: &World, rivers: &[RiverStretch], society: &Society, realms: &Realms, params: &AliveParams) -> Routes {
    let (height_m, hydrology, climate) = match &w.normal {
        Some(n) => (&n.height_m, Some(&n.hydrology), &n.climate),
        None => (&w.tectonics.height_m, w.hydrology.as_ref(), &w.climate),
    };
    let town = |t: &rg_settle::Settlement| TownAt {
        id: t.id.0,
        dir: t.dir,
        population: t.population,
        seat: realms.states.iter().any(|s| s.id.0 == t.id.0),
        harbour: t.port.filter(|p| p.kind == PortKind::Sea).and_then(|p| Some((p.water, p.sea?))),
        only_trails: realms.cultures.get(realms.culture.nearest(t.dir) as usize).is_some_and(|c| c.way == WayOfLife::Nomads),
    };
    let towns: Vec<TownAt> = society.settlements.iter().map(town).collect();
    rg_routes::routes(&RoutesInput {
        radius_m: w.params.tectonics.radius_m,
        height_m,
        lake_depth_m: hydrology.map(|h| &h.lake_depth_m),
        rivers,
        climate,
        towns: &towns,
        states: &realms.state,
        roads: params.settle.tech > TechLevel::EarlyFarming,
        edits: &params.edits.of_roads(w.params.tectonics.seed, society, w.params.tectonics.radius_m),
    })
}

/// The rivers with their discharge. `mean_runoff_mm`: of the planet's land, per year.
pub(super) fn rivers_of(hydrology: Option<&crate::Hydrology>, mean_runoff_mm: f64) -> Vec<RiverStretch> {
    let to_m3s = to_m3s(mean_runoff_mm);
    // As precise as in the world file, so that a loaded world gives the same people.
    let as_saved = |d: glam::DVec3| d.as_vec3().as_dvec3();
    let stretch = |r: &rg_erosion::RiverSegment| RiverStretch { from: as_saved(r.from), to: as_saved(r.to), discharge_m3s: (r.area_km2 as f64 * to_m3s) as f32 };
    hydrology.iter().flat_map(|h| &h.rivers).map(stretch).collect()
}

/// Upstream area (km², weighted by runoff) to discharge: mm/yr over km² to m³/s.
pub(super) fn to_m3s(mean_runoff_mm: f64) -> f64 {
    mean_runoff_mm * 1e3 / 3.156e7
}

/// The world's rivers as roads and realms see them.
pub fn rivers(w: &World) -> Vec<RiverStretch> {
    let (height_m, hydrology, climate) = match &w.normal {
        Some(n) => (&n.height_m, Some(&n.hydrology), &n.climate),
        None => (&w.tectonics.height_m, w.hydrology.as_ref(), &w.climate),
    };
    let runoff = crate::water_balance(&w.params.planet, climate, height_m).mean_land_runoff_mm;
    rivers_of(hydrology, runoff)
}

/// Lay the roads of a world that has people, for tools.
pub fn routes_of(w: &World) -> Option<Routes> {
    let a = w.alive.as_ref()?;
    Some(lay(w, &rivers(w), &a.society, &a.realms, &w.params.alive))
}

/// The JSON in `alive.routes`. The points of the lines are in `alive.route_points`: x, y, z in
/// single precision, one line after the other, roads first.
#[derive(Serialize, Deserialize)]
struct File {
    #[serde(flatten)]
    routes: Routes,
    /// Points in each line.
    points: Vec<u32>,
}

pub(super) fn to_chunks(routes: &Routes) -> [Chunk; 2] {
    let points = routes.lines().map(|l| l.len() as u32).collect();
    let xyz: Vec<f32> = routes.lines().flatten().flat_map(|d| d.as_vec3().to_array()).collect();
    let bytes = serde_json::to_vec(&File { routes: routes.clone(), points }).expect("plain data");
    [Chunk { name: "alive.routes".into(), kind: ChunkKind::Bytes, bytes }, Chunk::f32s("alive.route_points", &xyz)]
}

pub(super) fn from_chunks(json: &[u8], xyz: &[f32]) -> Result<Routes, String> {
    let wrong = |what: &str| format!("alive.routes: {what}");
    let File { mut routes, points } = serde_json::from_slice(json).map_err(|e| wrong(&e.to_string()))?;
    let knots = routes.knots.len() as u32;
    let mut ends = routes.roads.iter().map(|r| r.ends).chain(routes.sea.iter().map(|s| s.ends));
    if ends.any(|e| e[0].max(e[1]) >= knots) {
        return Err(wrong("a road ends nowhere"));
    }
    let all = routes.roads.len() as u32;
    if routes.crossings.iter().map(|c| c.road).chain(routes.passes.iter().map(|p| p.road)).any(|r| r >= all) {
        return Err(wrong("a bridge or pass without a road"));
    }
    // A damaged number would make a search run forever, or draw a line through the planet.
    let amount = |v: f64| (0.0..=1e6).contains(&v);
    let unit = |d: glam::DVec3| (d.length() - 1.0).abs() < 1e-3;
    let numbers = routes.roads.iter().all(|r| amount(r.km) && amount(r.walk_h))
        && routes.sea.iter().all(|s| amount(s.km) && amount(s.out_days) && amount(s.home_days))
        && routes.crossings.iter().all(|c| unit(c.at) && amount(c.discharge_m3s as f64))
        && routes.passes.iter().all(|p| unit(p.at) && p.height_m.is_finite())
        && routes.knots.iter().all(|k| unit(k.at))
        && xyz.chunks_exact(3).all(|c| unit(Vec3::from_slice(c).as_dvec3()));
    if !numbers {
        return Err(wrong("a number that can't be"));
    }
    let count: usize = points.iter().map(|&n| n as usize).sum();
    if points.len() != routes.lines().count() || xyz.len() != 3 * count || points.iter().any(|&n| n < 2) {
        return Err(wrong("the lines don't fit the roads"));
    }
    let mut rest = xyz.chunks_exact(3).map(|c| Vec3::from_slice(c).as_dvec3());
    for (line, n) in routes.lines_mut().zip(points) {
        *line = rest.by_ref().take(n as usize).collect();
    }
    Ok(routes)
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use glam::DVec3;
    use rg_routes::{Crossing, CrossingKind, Knot, Pass, Road, RoadClass, SeaRoute};
    use std::collections::BTreeSet;

    /// Taking one town away changes the roads around it, not those on the other side of the world.
    #[test]
    fn far_roads_stay_when_a_town_goes() {
        let mut w = super::super::tests::small_world();
        w.alive = super::super::populate(&w, &|_| true);
        let before = w.alive.clone().unwrap();
        let town = before.society.settlements.iter().find(|t| !before.realms.states.iter().any(|s| s.id.0 == t.id.0)).unwrap();
        let mut p = w.params.alive.clone();
        p.edits.remove_town(w.params.tectonics.seed, town);
        let after = super::super::settle_again(&w, &p, &|_| true).unwrap();
        assert!(after.society.settlements.iter().all(|t| t.id != town.id));
        // A road is the same when its line is, to the last bit.
        let line = |r: &Road| -> Vec<u64> { r.line.iter().flat_map(|d| d.to_array()).map(f64::to_bits).collect() };
        let new: BTreeSet<(RoadClass, Vec<u64>)> = after.routes.roads.iter().map(|r| (r.class, line(r))).collect();
        let mut shares = [[0u32; 2]; 6];
        for r in &before.routes.roads {
            let far = (r.line[r.line.len() / 2].angle_between(town.dir) * 6.371 / 2.0) as usize;
            shares[far.min(5)][new.contains(&(r.class, line(r))) as usize] += 1;
        }
        println!("changed, same by distance (steps of 2,000 km): {shares:?}");
        let (changed, same) = shares[1..].iter().fold((0, 0), |s, x| (s.0 + x[0], s.1 + x[1]));
        assert!(changed * 50 <= same, "{shares:?}");
    }

    /// One of everything that is stored as a word: two lines with two points each.
    pub fn one_of_each() -> serde_json::Value {
        let at = DVec3::new(0.0, 0.6, 0.8);
        let road = |class| Road { ends: [0, 1], class, line: Vec::new(), km: 30.0, walk_h: 6.0 };
        let routes = Routes {
            knots: vec![Knot { at, town: Some(3) }, Knot { at, town: None }],
            roads: [RoadClass::Trail, RoadClass::Side, RoadClass::Main].map(road).into(),
            crossings: [CrossingKind::Ford, CrossingKind::Bridge, CrossingKind::Ferry].map(|kind| Crossing { at, kind, discharge_m3s: 60.0, road: 2 }).into(),
            passes: vec![Pass { at, height_m: 1200.0, road: 0 }],
            sea: vec![SeaRoute { ends: [1, 0], line: Vec::new(), km: 200.0, out_days: 1.0, home_days: 2.0, months: 7, ferry: true, river: true }],
        };
        serde_json::to_value(File { routes, points: vec![2; 4] }).unwrap()
    }

    #[test]
    fn damaged_routes_are_refused() {
        let read = |change: &dyn Fn(&mut serde_json::Value), numbers: usize| {
            let mut v = one_of_each();
            change(&mut v);
            from_chunks(v.to_string().as_bytes(), &[0.6, 0.8, 0.0].repeat(numbers / 3))
        };
        assert_eq!(read(&|_| (), 24).unwrap().lines().count(), 4);
        assert!(read(&|_| (), 21).is_err());
        assert!(read(&|v| v["points"] = serde_json::json!([2, 2, 3, 1]), 24).is_err());
        assert!(read(&|v| v["sea"][0]["ends"][1] = 2.into(), 24).is_err());
        assert!(read(&|v| v["passes"][0]["road"] = 3.into(), 24).is_err());
        // Numbers with which a search would never end, or a line would leave the ground.
        assert!(read(&|v| v["roads"][0]["walk_h"] = 1e300.into(), 24).is_err());
        assert!(read(&|v| v["sea"][0]["home_days"] = (-1.0).into(), 24).is_err());
        assert!(read(&|v| v["knots"][0]["at"] = serde_json::json!([0.0, 0.0, 0.0]), 24).is_err());
        let json = one_of_each().to_string();
        for bad in [f32::NAN, f32::INFINITY, 7.0] {
            let mut xyz = [0.6, 0.8, 0.0].repeat(8);
            assert!(from_chunks(json.as_bytes(), &xyz).is_ok());
            xyz[4] = bad;
            assert!(from_chunks(json.as_bytes(), &xyz).is_err());
        }
    }
}
