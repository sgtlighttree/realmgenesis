//! Roads and sea routes between the towns of a world.

use crate::World;
use rg_realms::{Realms, RiverStretch, WayOfLife};
use glam::Vec3;
use rg_routes::{Routes, RoutesInput, TownAt};
use rg_world::{Chunk, ChunkKind};
use serde::{Deserialize, Serialize};
use rg_settle::{PortKind, Society, TechLevel};

/// Lay the roads. Like the towns, always on Normal's ground.
pub(super) fn lay(w: &World, rivers: &[RiverStretch], society: &Society, realms: &Realms, tech: TechLevel) -> Routes {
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
        roads: tech > TechLevel::EarlyFarming,
    })
}

/// The rivers with their discharge. `mean_runoff_mm`: of the planet's land, per year.
pub(super) fn rivers_of(hydrology: Option<&crate::Hydrology>, mean_runoff_mm: f64) -> Vec<RiverStretch> {
    let to_m3s = to_m3s(mean_runoff_mm);
    let stretch = |r: &rg_erosion::RiverSegment| RiverStretch { from: r.from, to: r.to, discharge_m3s: (r.area_km2 as f64 * to_m3s) as f32 };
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
    Some(lay(w, &rivers(w), &a.society, &a.realms, w.params.alive.settle.tech))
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
    use std::collections::BTreeMap;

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
        let key = |r: &rg_routes::Routes| -> BTreeMap<_, _> { r.roads.iter().map(|x| (x.ends.map(|e| r.knots[e as usize].town), (x.class, x.line[x.line.len() / 2]))).collect() };
        let (old, new) = (key(&before.routes), key(&after.routes));
        let mut shares = [[0u32; 2]; 6];
        for (ends, (class, middle)) in &old {
            let far = (middle.angle_between(town.dir) * 6.371 / 2.0) as usize;
            let same = new.get(ends).is_some_and(|n| n.0 == *class && n.1.distance(*middle) < 1e-4);
            shares[far.min(5)][same as usize] += 1;
        }
        println!("changed, same by distance (steps of 2,000 km): {shares:?}");
        let (changed, same) = shares[1..].iter().fold((0, 0), |s, x| (s.0 + x[0], s.1 + x[1]));
        assert!(changed * 50 <= same, "{shares:?}");
    }

    /// One of everything that is stored as a word: two lines with two points each.
    pub fn one_of_each() -> serde_json::Value {
        let at = DVec3::new(0.0, 0.5, 0.75);
        let road = |class| Road { ends: [0, 1], class, line: Vec::new(), km: 30.0, walk_h: 6.0 };
        let routes = Routes {
            knots: vec![Knot { at, town: Some(3) }, Knot { at, town: None }],
            roads: [RoadClass::Trail, RoadClass::Side, RoadClass::Main].map(road).into(),
            crossings: [CrossingKind::Ford, CrossingKind::Bridge, CrossingKind::Ferry].map(|kind| Crossing { at, kind, discharge_m3s: 60.0, road: 2 }).into(),
            passes: vec![Pass { at, height_m: 1200.0, road: 0 }],
            sea: vec![SeaRoute { ends: [1, 0], line: Vec::new(), km: 200.0, out_days: 1.0, home_days: 2.0, months: 7, ferry: true }],
        };
        serde_json::to_value(File { routes, points: vec![2; 4] }).unwrap()
    }

    #[test]
    fn damaged_routes_are_refused() {
        let read = |change: &dyn Fn(&mut serde_json::Value), numbers: usize| {
            let mut v = one_of_each();
            change(&mut v);
            from_chunks(v.to_string().as_bytes(), &vec![0.5; numbers])
        };
        assert_eq!(read(&|_| (), 24).unwrap().lines().count(), 4);
        assert!(read(&|_| (), 21).is_err());
        assert!(read(&|v| v["points"] = serde_json::json!([2, 2, 3, 1]), 24).is_err());
        assert!(read(&|v| v["sea"][0]["ends"][1] = 2.into(), 24).is_err());
        assert!(read(&|v| v["passes"][0]["road"] = 3.into(), 24).is_err());
    }
}
