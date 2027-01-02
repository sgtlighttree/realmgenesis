//! Roads the user built or took away. They are applied one after the other to the finished
//! network, so that each changes only what is around it.

use crate::land::{Land, NO_WAY};
use crate::network::{drawn, stretches};
use crate::roads::{Laid, Search, edges, rough, without_triangles};
use crate::{RoadEdit, RoadEnd, TownAt};
use glam::DVec3;
use std::collections::{BTreeMap, BTreeSet};

/// A stretch that was taken away runs this near to where it was, km. The terrain may have changed
/// a little since.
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
            RoadEdit::Remove { at, ends } => {
                if let Some(chain) = meant(land, laid, towns, &cell_of, &mut search, *at, ends) {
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

/// The way along roads from one end to the other that was taken away. Where the roads are others
/// now, so that there is none, nothing is: a road that nobody pointed at must never go.
fn meant(land: &Land, laid: &Laid, towns: &[TownAt], cell_of: &BTreeMap<u32, usize>, search: &mut Search, at: DVec3, ends: &[RoadEnd; 2]) -> Option<Vec<usize>> {
    let far = |chain: &[usize]| {
        let line = drawn(land, chain);
        line.windows(2).map(|w| to_piece(at, w[0], w[1])).fold(f64::INFINITY, f64::min) * land.radius_km
    };
    let has_road = |a: usize| edges(land, a).any(|e| laid.class[e].is_some());
    let cell = |e: &RoadEnd| match e {
        RoadEnd::Town(id) => cell_of.get(id).copied(),
        RoadEnd::Fork(d) => {
            let a = land.grid.nearest_node(*d);
            let away = |a: usize| land.at[a].map_or(f64::INFINITY, |p| p.distance(*d));
            land.grid.neighbors(a).iter().map(|&b| b as usize).chain([a]).filter(|&a| has_road(a)).min_by(|&p, &q| away(p).total_cmp(&away(q)).then(p.cmp(&q)))
        }
    };
    let (p, q) = (cell(&ends[0])?, cell(&ends[1])?);
    // A road straight from one to the other is the one, between towns wherever they have moved.
    // Several can join the same two.
    let between_towns = ends.iter().all(|e| matches!(e, RoadEnd::Town(_)));
    let chains = stretches(land, laid, towns).1.into_iter().map(|c| c.0);
    let same = chains.filter(|c| [(p, q), (q, p)].contains(&(c[0], c[c.len() - 1])));
    if let Some(chain) = same.min_by(|c, d| far(c).total_cmp(&far(d))).filter(|c| between_towns || far(c) <= REACH_KM) {
        return Some(chain);
    }
    // Forks may have come or gone on the way since, but it leads through no other town.
    let town_cells: BTreeSet<usize> = cell_of.values().copied().collect();
    let along = |e: usize, b: u32| {
        let open = laid.class[e].is_some() && (b as usize == q || !town_cells.contains(&(b as usize)));
        if open { land.road_s[e] } else { NO_WAY }
    };
    let (_, path) = search.run(land, p, NO_WAY - 1, along, |a, _| a == q)?;
    (path.len() > 1 && far(&path) <= REACH_KM).then_some(path)
}

/// Distance from `d` to the straight piece `p`-`q`, in radii.
fn to_piece(d: DVec3, p: DVec3, q: DVec3) -> f64 {
    let along = q - p;
    let t = ((d - p).dot(along) / along.length_squared().max(1e-18)).clamp(0.0, 1.0);
    (p + along * t).distance(d)
}
