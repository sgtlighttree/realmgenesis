//! Roads the user built or took away. They are applied one after the other to the finished
//! network, so that each changes only what is around it.

use crate::land::{Land, NO_WAY};
use crate::network::{drawn, stretches};
use crate::roads::{Laid, Search, edges, rough, without_triangles};
use crate::{RoadEdit, TownAt};
use glam::DVec3;
use std::collections::{BTreeMap, BTreeSet};

/// A stretch that was taken away is looked for this far from where it was, km. The terrain may
/// have changed a little since.
const REACH_KM: f64 = 30.0;

pub fn apply(land: &Land, edits: &[RoadEdit], towns: &[TownAt], laid: &mut Laid) {
    if edits.is_empty() {
        return;
    }
    let cell_of: BTreeMap<u32, usize> = towns.iter().map(|t| (t.id, land.grid.nearest_node(t.dir))).collect();
    let mut search = Search::new(land.grid.n);
    for e in edits {
        match e {
            RoadEdit::Build { from, to, class } => {
                let (Some(&p), Some(&q)) = (cell_of.get(from), cell_of.get(to)) else { continue };
                // An old road helps less than when the generator builds: the user wants the direct way.
                let cost = |e: usize, _| match (laid.class[e], rough(land.road_s[e])) {
                    (Some(_), s) if s != NO_WAY => s / 10 * 9,
                    (_, s) => s,
                };
                let Some((_, path)) = search.run(land, p, NO_WAY - 1, cost, |a, _| a == q) else { continue };
                laid.set(land, &path, *class);
                let around: BTreeSet<usize> = path.iter().flat_map(|&a| land.grid.neighbors(a).iter().map(|&b| b as usize).chain([a])).collect();
                without_triangles(land, &mut laid.class, around.into_iter());
            }
            RoadEdit::Remove { at, towns: ends } => {
                if let Some(chain) = meant(land, laid, towns, *at, ends) {
                    for w in chain.windows(2) {
                        for (a, b) in [(w[0], w[1]), (w[1], w[0])] {
                            let e = edges(land, a).find(|&e| land.grid.adj[e] as usize == b).expect("neighbours");
                            laid.class[e] = None;
                        }
                    }
                }
            }
        }
    }
}

/// The stretch between the same towns as then, nearest to `at`; else any that runs close by.
fn meant(land: &Land, laid: &Laid, towns: &[TownAt], at: DVec3, ends: &[u32]) -> Option<Vec<usize>> {
    let (knots, chains) = stretches(land, laid, towns);
    let ends: BTreeSet<u32> = ends.iter().copied().collect();
    let far = |chain: &[usize]| {
        let line = drawn(land, chain);
        line.windows(2).map(|w| to_piece(at, w[0], w[1])).fold(f64::INFINITY, f64::min) * land.radius_km
    };
    // Cells are 20 km wide, and a drawn line cuts corners.
    let is_near = |chain: &[usize], km: f64| chain.iter().any(|&a| land.grid.dir[a].distance(at) * land.radius_km < km);
    let mut best: Option<(bool, f64, usize)> = None;
    for (k, (chain, _)) in chains.iter().enumerate() {
        let here: BTreeSet<u32> = [chain[0], chain[chain.len() - 1]].iter().filter_map(|a| knots[a]).collect();
        let same = here == ends;
        // Two towns say which road it is, wherever they have moved.
        if !(same && ends.len() == 2 || is_near(chain, 4.0 * REACH_KM)) {
            continue;
        }
        let km = far(chain);
        if km > REACH_KM && !(same && ends.len() == 2) {
            continue;
        }
        let rank = (!same, km, k);
        if best.is_none_or(|b| rank < b) {
            best = Some(rank);
        }
    }
    best.map(|b| chains[b.2].0.clone())
}

/// Distance from `d` to the straight piece `p`-`q`, in radii.
fn to_piece(d: DVec3, p: DVec3, q: DVec3) -> f64 {
    let along = q - p;
    let t = ((d - p).dot(along) / along.length_squared().max(1e-18)).clamp(0.0, 1.0);
    (p + along * t).distance(d)
}
