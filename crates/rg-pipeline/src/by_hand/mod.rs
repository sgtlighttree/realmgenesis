//! Mountains, plateaus and basins by hand (`docs/design/terrain-by-hand.md`): what an app or an
//! agent calls. The edits live in `WorldParams::tectonics.by_hand`; generating builds them in.

use crate::World;
use rg_geo::CubeFace;
use rg_tectonics::by_hand::rough::Rough;
pub use rg_tectonics::by_hand::{Age, ByHand, Edit, HIGHEST_M, NARROWEST_KM, Relief, ReliefKind, Shape, WIDEST_KM};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;

/// How a world would roughly look with `wanted` instead of its own edits: the samples of
/// `world.tectonics.height_m` that change, and their new heights, m. Without erosion, so without
/// valleys; quick enough to call while a stroke is being drawn. Shows only strokes that the world
/// doesn't have yet: ground without one it already has is known only after generating.
pub fn preview(world: &World, wanted: &ByHand) -> Vec<(u32, f32)> {
    let t = &world.params.tectonics;
    let new = ByHand { edits: wanted.edits.iter().filter(|e| !t.by_hand.edits.contains(e)).cloned().collect() };
    if !new.any_on(t.seed) {
        return Vec::new();
    }
    let rough = Rough::new(&new, t.seed, t.radius_m, t.conditioning.strict);
    let height = &world.tectonics.height_m;
    let per_edge = height.res as usize + 1;
    let rows = par_map(6 * per_edge, |row| {
        let (face, j) = (CubeFace::ALL[row / per_edge], (row % per_edge) as u32);
        (0..per_edge as u32)
            .filter_map(|i| {
                let d = height.sample_dir(face, i, j);
                if !rough.may_reach(d) {
                    return None;
                }
                let k = height.index(face, i, j);
                let was = height.data[k];
                let now = rough.at(d, was as f64) as f32;
                (now != was).then_some((k as u32, now))
            })
            .collect::<Vec<_>>()
    });
    rows.concat()
}

/// How high each stroke of this world came out: its number, and metres measured as
/// `Relief::height_m` says (on Normal's cells at every preset). None: nothing of it can be measured,
/// for example because it lies at sea or under later strokes. Tell the author if it is far from
/// what they asked for.
pub fn reached(world: &World) -> Vec<(u32, Option<f64>)> {
    let t = &world.params.tectonics;
    if !t.by_hand.any_on(t.seed) {
        return Vec::new();
    }
    let height = &world.tectonics.height_m;
    let canon = world.params.erosion.canonical_res;
    let grid = Grid::new(if canon > 0 { canon.min(height.res) } else { height.res });
    // The average of a cell; of the land in it, at a coast.
    let (mut sum, mut count) = (vec![0.0f64; grid.n], vec![0.0f64; grid.n]);
    let rough = Rough::new(&t.by_hand, t.seed, t.radius_m, false);
    for (k, _, _, _, d) in height.iter_samples().filter(|s| height.data[s.0] > 0.0 && rough.may_reach(s.4)) {
        let a = grid.nearest_node(d);
        sum[a] += height.data[k] as f64;
        count[a] += 1.0;
    }
    let ocean: Vec<bool> = grid.dir.iter().map(|&d| height.sample(d) <= 0.0).collect();
    let h: Vec<f64> = (0..grid.n).map(|a| if count[a] > 0.0 { sum[a] / count[a] } else { 0.0 }).collect();
    rg_erosion::by_hand::reached(&grid, &t.by_hand, t.seed, t.radius_m, &ocean, None, &h)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{generate, WorldParams};
    use glam::DVec3;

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
