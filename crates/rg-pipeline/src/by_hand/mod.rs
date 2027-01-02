//! Mountains, plateaus and basins by hand (`docs/design/terrain-by-hand.md`): what an app or an
//! agent calls. The edits live in `WorldParams::tectonics.by_hand`; generating builds them in.

use crate::World;
use glam::DVec3;
use rg_geo::{CubeFace, CubeField};
use rg_erosion::RiverSegment;
use rg_tectonics::by_hand::rough::Rough;
use rg_tectonics::by_hand::{Line, lake};
pub use rg_tectonics::by_hand::{Age, ByHand, Edit, HIGHEST_M, NARROWEST_KM, DEEPEST_LAKE_M, Lake, NARROWEST_LAKE_KM, Relief, ReliefKind, River, Shape, WIDEST_KM, WIDEST_LAKE_KM};
pub use rg_tectonics::by_hand::landmass::{self, Move};
pub use rg_tectonics::moved::Refused;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{par_map, par_map_heavy};
use std::collections::BTreeMap;

/// How a world would roughly look with `wanted` instead of its own edits: the samples of
/// `world.tectonics.height_m` that change, and their new heights, m. Without erosion, so without
/// valleys; quick enough to call while a stroke is being drawn. Shows only strokes that the world
/// doesn't have yet: ground without one it already has is known only after generating.
pub fn preview(world: &World, wanted: &ByHand) -> Vec<(u32, f32)> {
    let t = &world.params.tectonics;
    // Where they lie once every move is made, also one that isn't in the world yet.
    let fresh: Vec<u32> = wanted.edits.iter().filter(|e| !t.by_hand.edits.contains(e)).map(|e| e.id).collect();
    let mut new = wanted.placed(t.seed);
    new.edits.retain(|e| fresh.contains(&e.id));
    if !new.any_on(t.seed) {
        return Vec::new();
    }
    let rough = Rough::new(&new, t.seed, t.radius_m, t.conditioning.strict);
    let height = &world.tectonics.height_m;
    let near = samples_near(height, &rough, t.radius_m);
    let now = par_map(near.len(), |k| rough.at(near[k].1, height.data[near[k].0] as f64) as f32);
    near.iter().zip(now).filter(|((k, _), now)| *now != height.data[*k]).map(|((k, _), now)| (*k as u32, now)).collect()
}

/// The samples that strokes can touch, and where they are. Far from any, whole pieces of a row are
/// left out at once.
fn samples_near(height: &CubeField<f32>, rough: &Rough, radius_m: f64) -> Vec<(usize, DVec3)> {
    const PIECE: u32 = 32;
    let edge = height.res + 1;
    // A cell is widest in the middle of a face: 2 / res.
    let half_m = PIECE as f64 / height.res as f64 * radius_m;
    let rows = par_map_heavy(6 * edge as usize, |row| {
        let (face, j) = (CubeFace::ALL[row / edge as usize], row as u32 % edge);
        let mut out = Vec::new();
        for start in (0..edge).step_by(PIECE as usize) {
            let end = (start + PIECE).min(edge);
            if rough.may_reach_within(height.sample_dir(face, (start + end) / 2, j), half_m) {
                out.extend((start..end).map(|i| (height.index(face, i, j), height.sample_dir(face, i, j))).filter(|s| rough.may_reach(s.1)));
            }
        }
        out
    });
    rows.concat()
}

/// The samples of the shown world that drawn lakes would cover.
pub fn covers(world: &World, lakes: &[&Lake]) -> Vec<u32> {
    let t = &world.params.tectonics;
    let height = &world.tectonics.height_m;
    let salt = rg_noise::salt(t.seed, rg_erosion::by_hand::SHORES);
    let lines: Vec<Line> = lakes.iter().map(|l| Line::new(&l.path, t.radius_m, 100.0 * l.width_km)).collect();
    let rows = par_map_heavy(6 * (height.res as usize + 1), |row| {
        let edge = height.res + 1;
        let (face, j) = (CubeFace::ALL[row / edge as usize], row as u32 % edge);
        let wet = |d: DVec3| lakes.iter().zip(&lines).any(|(l, line)| lake::across(l, line, t.radius_m, salt, d).is_some());
        (0..edge).filter(|&i| height.data[height.index(face, i, j)] > 0.0 && wet(height.sample_dir(face, i, j))).map(|i| height.index(face, i, j) as u32).collect::<Vec<u32>>()
    });
    rows.concat()
}

/// How deep the water of a drawn lake (where it lies now, see `ByHand::placed`) is in its middle; None if it isn't there.
pub fn depth_of(world: &World, lake: &Lake) -> Option<f64> {
    let line = Line::new(&lake.path, world.params.tectonics.radius_m, 10_000.0);
    let depth = &world.hydrology.as_ref()?.lake_depth_m;
    let steps = 20;
    let along = (0..=steps).map(|k| depth.sample(line.at(line.length_m() * k as f64 / steps as f64)) as f64);
    Some(along.fold(0.0, f64::max)).filter(|&d| d > 2.0)
}

/// Is a drawn river there: does water run by most of the land under its line?
pub fn flows(world: &World, river: &River) -> bool {
    let t = &world.params.tectonics;
    let Some(hydrology) = &world.hydrology else { return false };
    let line = Line::new(&river.path, t.radius_m, 10_000.0);
    // A course may leave its line by four cells (`river::lay`).
    let cell_m = std::f64::consts::FRAC_PI_2 * t.radius_m / hydrology.flow_dir.res as f64;
    let near_m = (4.0 * cell_m).max(80_000.0);
    // Down the water from its source, not any river that happens to run along here.
    let near: Vec<&RiverSegment> = hydrology.rivers.iter().filter(|r| line.may_reach(r.from, near_m) && line.spot(r.from, near_m).is_some()).collect();
    let key = |d: DVec3| [d.x, d.y, d.z].map(f64::to_bits);
    let next: BTreeMap<[u64; 3], &RiverSegment> = near.iter().map(|r| (key(r.from), *r)).collect();
    let down = |source: DVec3| -> Vec<f64> {
        let far = |r: &&&RiverSegment| (r.from - source).length();
        let mut at = near.iter().min_by(|a, b| far(a).total_cmp(&far(b))).copied();
        let mut along = Vec::new();
        while let Some(r) = at.filter(|_| along.len() <= near.len()) {
            along.extend(line.spot(r.from, near_m).map(|s| s.along_m));
            at = next.get(&key(r.to)).copied();
        }
        along
    };
    // It may have been drawn from the mouth.
    let ways = [0.0, line.length_m()].map(|end| down(line.at(end)));
    let mut wet = ways.into_iter().max_by_key(Vec::len).unwrap_or_default();
    wet.sort_by(f64::total_cmp);
    let steps = (line.length_m() / 20_000.0).ceil().max(1.0) as usize;
    let (mut land, mut with_river) = (0, 0);
    for along in (0..=steps).map(|k| line.length_m() * k as f64 / steps as f64) {
        if world.tectonics.height_m.sample(line.at(along)) > 0.0 {
            land += 1;
            let k = wet.partition_point(|&m| m < along - near_m);
            with_river += wet.get(k).is_some_and(|&m| m <= along + near_m) as u32;
        }
    }
    land > 0 && 3 * with_river > 2 * land
}

/// How high each stroke of this world came out: its number, and metres measured as
/// `Relief::height_m` says (on Normal's cells at every preset). None: nothing of it can be measured,
/// for example because it lies at sea or under later strokes. Tell the author if it is far from
/// what they asked for.
pub fn reached(world: &World) -> Vec<(u32, Option<f64>)> {
    let t = &world.params.tectonics;
    let drawn = t.by_hand.placed(t.seed);
    if !drawn.any_on(t.seed) {
        return Vec::new();
    }
    let height = &world.tectonics.height_m;
    let canon = world.params.erosion.canonical_res;
    let grid = Grid::new(if canon > 0 { canon.min(height.res) } else { height.res });
    // The average of a cell; of the land in it, at a coast.
    let (mut sum, mut count) = (vec![0.0f64; grid.n], vec![0.0f64; grid.n]);
    let rough = Rough::new(&drawn, t.seed, t.radius_m, false);
    for (k, d) in samples_near(height, &rough, t.radius_m).into_iter().filter(|s| height.data[s.0] > 0.0) {
        let a = grid.nearest_node(d);
        sum[a] += height.data[k] as f64;
        count[a] += 1.0;
    }
    let ocean = par_map(grid.n, |a| height.sample(grid.dir[a]) <= 0.0);
    let depth = world.hydrology.as_ref().filter(|_| drawn.lakes(t.seed).next().is_some()).map(|hy| &hy.lake_depth_m);
    let lake: Vec<bool> = (0..grid.n).map(|a| depth.is_some_and(|d| d.sample(grid.dir[a]) > 1.0)).collect();
    let h: Vec<f64> = (0..grid.n).map(|a| if count[a] > 0.0 { sum[a] / count[a] } else { 0.0 }).collect();
    rg_erosion::by_hand::reached(&grid, &drawn, t.seed, t.radius_m, &ocean, None, &h, &lake)
}

#[cfg(test)]
mod move_tests;
#[cfg(test)]
mod tests {
    use super::*;
    use crate::{generate, WorldParams};
    use rg_geo::DetMath;

    /// Coarse, but with everything a real one goes through.
    fn params() -> WorldParams {
        let mut p = WorldParams::default();
        (p.tectonics.seed, p.tectonics.res, p.erosion.canonical_res) = (1, 96, 96);
        p
    }

    fn with(mut p: WorldParams, reliefs: &[Relief]) -> WorldParams {
        for r in reliefs {
            p.tectonics.by_hand.add(Shape::Relief(r.clone()), p.tectonics.seed).unwrap();
        }
        p
    }

    /// The place furthest from the sea.
    fn inland(w: &World) -> DVec3 {
        let h = &w.tectonics.height_m;
        let sea: Vec<DVec3> = h.iter_samples().filter(|s| h.data[s.0] <= 0.0).step_by(7).map(|s| s.4).collect();
        let land: Vec<DVec3> = h.iter_samples().filter(|s| h.data[s.0] > 0.0).step_by(5).map(|s| s.4).collect();
        let far = par_map(land.len(), |k| sea.iter().map(|s| s.dot(land[k])).fold(-1.0, f64::max));
        land[(0..land.len()).min_by(|&a, &b| far[a].total_cmp(&far[b])).unwrap()]
    }

    fn round(kind: ReliefKind, at: DVec3, width_km: f64, height_m: f64) -> Relief {
        Relief { kind, path: vec![at], width_km, height_m, age: Age::Young }
    }

    /// Heights are met, other river basins don't move at all, no river runs into a pit, and the
    /// file brings the edits back.
    #[test]
    fn a_plateau_stands_as_asked_and_the_rest_of_the_world_stays() {
        let plain = generate(&params());
        let at = inland(&plain);
        let p = with(params(), &[round(ReliefKind::Plateau, at, 1500.0, 3000.0)]);
        let w = generate(&p);
        let stands = reached(&w)[0].1.unwrap();
        assert!((stands / 3000.0 - 1.0).abs() < 0.15, "stands at {stands:.0} m");

        let (a, b) = (&plain.tectonics.height_m, &w.tectonics.height_m);
        assert!((0..a.data.len()).all(|k| (a.data[k] > 0.0) == (b.data[k] > 0.0)), "the coast moved");
        let land = a.data.iter().filter(|h| **h > 0.0).count();
        let moved = (0..a.data.len()).filter(|&k| a.data[k] != b.data[k]).count();
        assert!(moved > 100 && moved < land * 2 / 3, "{moved} of {land} samples moved");
        // On other continents nothing.
        let there = a.iter_samples().filter(|s| s.4.dot(at) < 0.0 && a.data[s.0] > 0.0).map(|s| s.0);
        let there: Vec<usize> = there.collect();
        assert!(there.len() > 100);
        assert!(there.iter().all(|&k| a.data[k] == b.data[k]), "the other side of the planet changed");

        let file = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
        assert_eq!(file.params.tectonics.by_hand, p.tectonics.by_hand);
        assert_eq!(reached(&file)[0].1, Some(stands));
    }

    #[test]
    fn a_range_in_the_sea_makes_land_unless_coasts_are_drawn() {
        let mut p = params();
        let plain = generate(&p);
        let h = &plain.tectonics.height_m;
        let deep = h.iter_samples().min_by(|a, b| h.data[a.0].total_cmp(&h.data[b.0])).unwrap().4;
        let range = Relief { kind: ReliefKind::Range, path: vec![deep, (deep + 0.2 * deep.any_orthonormal_vector()).normalize()], width_km: 600.0, height_m: 3000.0, age: Age::Young };
        let land = |w: &World| w.tectonics.height_m.sample(deep) > 0.0;
        assert!(!land(&plain) && land(&generate(&with(p.clone(), std::slice::from_ref(&range)))));
        p.tectonics.conditioning.strict = true;
        assert!(!land(&generate(&with(p, &[range]))));
    }

    /// A range in land that drains to an inland sea: the sea and what drains to it from elsewhere
    /// stay, and the range's own rivers still find it. (The sea used to be walled off, so rivers
    /// ran backwards and the land filled up from its divides.)
    #[test]
    fn a_range_above_an_inland_sea_leaves_the_sea() {
        let plain = generate(&params());
        let height = &plain.tectonics.height_m;
        let grid = rg_tectonics::grid::Grid::new(height.res);
        let hydrology = plain.hydrology.as_ref().unwrap();
        let end = |w: &World, from: usize| {
            let hydrology = w.hydrology.as_ref().unwrap();
            let mut at = from;
            for _ in 0..500 {
                let v = hydrology.flow_dir.data[grid.node_sample[at] as usize];
                let v = DVec3::new(v[0] as f64, v[1] as f64, v[2] as f64);
                if v.length() < 0.5 {
                    break;
                }
                let along = |b: usize| (grid.dir[b] - grid.dir[at]).normalize().dot(v);
                at = grid.neighbors(at).iter().map(|&b| b as usize).max_by(|&a, &b| along(a).total_cmp(&along(b))).unwrap();
            }
            at
        };
        let land = |a: usize| height.data[grid.node_sample[a] as usize] > 0.0;
        let water = |a: usize| hydrology.lake_depth_m.data[grid.node_sample[a] as usize] > 0.0;
        // The land that is furthest from the inland water it drains to.
        let far = par_map(grid.n, |a| if land(a) && !water(a) { let e = end(&plain, a); if land(e) && water(e) { grid.dir[a].distance(grid.dir[e]) } else { 0.0 } } else { 0.0 });
        let at = (0..grid.n).max_by(|&a, &b| far[a].total_cmp(&far[b])).unwrap();
        assert!(far[at] * 6371.0 > 600.0, "no large inland catchment here, only {:.0} km", far[at] * 6371.0);
        let sea = end(&plain, at);

        let w = generate(&with(params(), &[round(ReliefKind::Range, grid.dir[at], 700.0, 3000.0)]));
        let new = |a: usize| w.tectonics.height_m.data[grid.node_sample[a] as usize];
        let old = |a: usize| height.data[grid.node_sample[a] as usize];
        assert_eq!(new(sea), old(sea), "the sea's bed moved");
        let highest = (0..grid.n).filter(|&a| new(a) != old(a)).map(new).fold(0.0, f32::max);
        assert!(highest < 5000.0, "land rose to {highest:.0} m");
        let stands = reached(&w)[0].1.unwrap();
        assert!((stands / 3000.0 - 1.0).abs() < 0.2, "stands at {stands:.0} m");
        // Most of what drained to the sea and was raised still does.
        let inland = |w: &World, a: usize| { let e = end(w, a); land(e) && grid.dir[e].distance(grid.dir[sea]) * 6371.0 < 1500.0 };
        let raised: Vec<usize> = (0..grid.n).filter(|&a| new(a) != old(a) && inland(&plain, a)).collect();
        let still = raised.iter().filter(|&&a| inland(&w, a)).count();
        assert!(still * 10 > raised.len() * 7, "only {still} of {} nodes still drain to the sea", raised.len());
    }

    /// From the furthest inland across the land to a coast that nature's rivers don't choose, through
    /// a new range: the water follows the line downhill all the way, and nothing is dammed up.
    #[test]
    fn a_river_runs_where_it_is_drawn() {
        let plain = generate(&params());
        let from = inland(&plain);
        let wet = |d: DVec3| plain.tectonics.height_m.sample(d) <= 0.0;
        // The longest straight way to the sea.
        let ways = (0..24).map(|k| {
            let a = k as f64 * std::f64::consts::TAU / 24.0;
            let (e, n) = (from.any_orthonormal_vector(), from.cross(from.any_orthonormal_vector()));
            let side = e * a.cos_det() + n * a.sin_det();
            let at = |t: f64| (from * t.cos_det() + side * t.sin_det()).normalize();
            let reach = (1..200).map(|s| 0.01 * s as f64).find(|&t| wet(at(t))).unwrap_or(2.0);
            (reach, (0..=20).map(|s| at((reach + 0.05) * s as f64 / 20.0)).collect::<Vec<_>>())
        });
        let (_, path) = ways.max_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
        let middle = path[path.len() / 2];
        let across = middle.cross(path[path.len() / 2 + 1]).normalize();
        let range = Relief { kind: ReliefKind::Range, path: vec![(middle - 0.12 * across).normalize(), (middle + 0.12 * across).normalize()], width_km: 400.0, height_m: 3000.0, age: Age::Young };
        let mut p = with(params(), &[range]);
        let river = River { path: path.clone() };
        assert!(!flows(&plain, &river), "nature has a river there already: the test says nothing");
        p.tectonics.by_hand.add(Shape::River(river.clone()), 1).unwrap();
        let w = generate(&p);
        assert!(flows(&w, &river));
        let source = w.tectonics.height_m.sample(from);
        let before = plain.tectonics.height_m.sample(from);
        assert!(source < before + 300.0, "the source stands at {source:.0} m, before at {before:.0} m");
        let file = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
        assert_eq!(file.params.tectonics.by_hand, p.tectonics.by_hand);
    }

    /// A lake in the middle of the land is level and as deep as asked, and its water gets out: no
    /// shore cell is lower than the water without being the way out.
    #[test]
    fn a_lake_is_full_and_level() {
        let at = inland(&generate(&params()));
        let mut p = params();
        let lake = Lake { path: vec![at], width_km: 700.0, depth_m: 60.0 };
        p.tectonics.by_hand.add(Shape::Lake(lake.clone()), 1).unwrap();
        let w = generate(&p);
        let (h, depth) = (&w.tectonics.height_m, &w.hydrology.as_ref().unwrap().lake_depth_m);
        let wet: Vec<usize> = covers(&w, &[&lake]).into_iter().map(|k| k as usize).filter(|&k| depth.data[k] > 0.0).collect();
        assert!(wet.len() > 15, "{} samples with water", wet.len());
        let level = |k: usize| h.data[k] + depth.data[k];
        let (low, high) = wet.iter().fold((f32::MAX, f32::MIN), |(a, b), &k| (a.min(level(k)), b.max(level(k))));
        assert!(high - low < 0.5, "from {low} to {high} m");
        assert!((depth_of(&w, &lake).unwrap() - 60.0).abs() < 15.0);
        // Land below the water next to it is where the river leaves: one place.
        let grid = Grid::new(h.res);
        let of = |a: usize| grid.node_sample[a] as usize;
        let shore: std::collections::BTreeSet<usize> =
            (0..grid.n).filter(|&a| wet.contains(&of(a))).flat_map(|a| grid.neighbors(a).iter().map(|&b| b as usize)).filter(|&b| depth.data[of(b)] <= 0.0 && h.data[of(b)] < low).collect();
        assert!((1..=3).contains(&shore.len()), "{} ways out", shore.len());
    }

    #[test]
    fn strokes_belong_to_their_seed() {
        let mut p = with(params(), &[round(ReliefKind::Plateau, DVec3::X, 1000.0, 3000.0)]);
        p.tectonics.seed = 2;
        let mut q = params();
        q.tectonics.seed = 2;
        assert_eq!(generate(&p).tectonics.height_m.data, generate(&q).tectonics.height_m.data);
        assert!(reached(&generate(&p)).is_empty());
    }
}
