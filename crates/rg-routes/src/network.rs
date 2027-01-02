//! From cells with a road to a network: stretches between towns and forks, with their bridges
//! and passes.

use crate::land::{Land, Met, WIDE_RIVER, crossing_h, without_returns};
use crate::lines::{length_km, pulled, rounded};
use crate::roads::Laid;
use crate::{Crossing, CrossingKind, Knot, Pass, Road, RoadClass, Routes, TownAt};
use glam::DVec3;
use rg_tectonics::util::par_map;
use std::collections::BTreeMap;

/// Rivers up to this can be forded, m³/s. Our estimate.
const FORD_RIVER: f32 = 300.0;
/// A pass lies this much above the lowest point of the road on both sides, m, …
const PASS_RISE: f64 = 300.0;
/// … within this distance, km.
const PASS_REACH: f64 = 100.0;
/// Bridges over one river closer than this, km, are the road touching its bends.
const BENDS_KM: f64 = 40.0;
/// A town on a river has its own bridge: none is noted this near to it, km.
const IN_TOWN_KM: f64 = 1.0;

/// The knots (cells where roads begin, end or meet, and every town), and the roads between them as
/// cells: each once, in a fixed order.
type Stretches = (BTreeMap<usize, Option<u32>>, Vec<(Vec<usize>, RoadClass)>);

pub fn stretches(land: &Land, laid: &Laid, towns: &[TownAt]) -> Stretches {
    let grid = land.grid;
    let mut town_at: BTreeMap<usize, u32> = BTreeMap::new();
    for t in towns {
        town_at.entry(grid.nearest_node(t.dir)).or_insert(t.id);
    }
    let edges = |a: usize| (grid.adj_start[a] as usize..grid.adj_start[a + 1] as usize).filter_map(|e| Some((grid.adj[e] as usize, laid.class[e]?)));
    let is_knot = |a: usize| {
        let mut around = edges(a);
        let two = (around.next(), around.next(), around.next());
        !matches!(two, (Some(p), Some(q), None) if p.1 == q.1) || town_at.contains_key(&a)
    };
    let knots: BTreeMap<usize, Option<u32>> = (0..grid.n).filter(|&a| town_at.contains_key(&a) || (edges(a).next().is_some() && is_knot(a))).map(|a| (a, town_at.get(&a).copied())).collect();

    // From every knot along each road to the next one; each stretch is met from both ends.
    let mut chains: Vec<(Vec<usize>, RoadClass)> = Vec::new();
    for &start in knots.keys() {
        for (first, class) in edges(start) {
            let mut chain = vec![start, first];
            while !knots.contains_key(&chain[chain.len() - 1]) {
                let [.., before, here] = chain[..] else { unreachable!() };
                chain.push(edges(here).find(|n| n.0 != before).expect("a road goes on where it is no knot").0);
            }
            let end = chain[chain.len() - 1];
            // Once only; a loop back to its own knot is a detour to nowhere.
            if start < end {
                chains.push((chain, class));
            }
        }
    }
    (knots, chains)
}

/// The corners of the road through these cells.
fn corners(land: &Land, chain: &[usize]) -> Vec<DVec3> {
    let path: Vec<DVec3> = chain.iter().map(|&a| land.at[a].expect("roads run where they can")).collect();
    pulled(&path, |p, q| land.effort(p, q), 1.0, 3)
}

/// The road through these cells as it is drawn.
pub fn drawn(land: &Land, chain: &[usize]) -> Vec<DVec3> {
    rounded(&corners(land, chain), land.radius_km, |d| land.is_dry(d))
}

pub fn network(land: &Land, laid: &Laid, towns: &[TownAt]) -> Routes {
    let (knot_at, chains) = stretches(land, laid, towns);
    let knots: Vec<Knot> = knot_at.iter().map(|(&a, &town)| Knot { at: land.at[a].expect("roads run where they can"), town }).collect();
    let knot_at: BTreeMap<usize, u32> = knot_at.keys().zip(0..).map(|(&a, k)| (a, k)).collect();
    let made = par_map(chains.len(), |k| {
        let (chain, class) = &chains[k];
        let ends = [knot_at[&chain[0]], knot_at[&chain[chain.len() - 1]]];
        let points = corners(land, chain);
        let line = rounded(&points, land.radius_km, |d| land.is_dry(d));
        let walk_h: f64 = points.windows(2).map(|w| land.road_h(w[0], w[1]).expect("a step that can be walked")).sum();
        let walk_h = if *class == RoadClass::Trail { walk_h / 0.6 } else { walk_h };
        let mut road = Road { ends, class: *class, km: length_km(&line, land.radius_km), walk_h, line };
        let crossings = crossings(land, &road, k as u32, ends.map(|e| knots[e as usize].town.is_some()));
        road.walk_h += crossings.iter().map(|c| crossing_h(c.discharge_m3s)).sum::<f64>();
        Some((crossings, pass(land, &road, k as u32), road))
    });
    let mut out = Routes { knots, ..Routes::default() };
    for (crossings, pass, road) in made.into_iter().flatten() {
        out.crossings.extend(crossings);
        out.passes.extend(pass);
        out.roads.push(road);
    }
    out
}

fn crossings(land: &Land, road: &Road, index: u32, towns: [bool; 2]) -> Vec<Crossing> {
    // Places along the road in km.
    let mut met: Vec<Met> = Vec::new();
    let mut km = vec![0.0];
    for w in road.line.windows(2) {
        let (start, len) = (km[km.len() - 1], w[0].distance(w[1]) * land.radius_km);
        met.extend(land.rivers_met(w[0], w[1]).iter().map(|m| Met { t: start + m.t * len, ..*m }));
        km.push(start + len);
    }
    let end = km[km.len() - 1];
    met.retain(|m| !(towns[0] && m.t < IN_TOWN_KM || towns[1] && m.t > end - IN_TOWN_KM));
    let kind = |q: f32| match q {
        q if q > WIDE_RIVER => CrossingKind::Ferry,
        q if q > FORD_RIVER || road.class > RoadClass::Trail => CrossingKind::Bridge,
        _ => CrossingKind::Ford,
    };
    let at = |t: f64| {
        let k = km.partition_point(|&s| s <= t).clamp(1, km.len() - 1);
        road.line[k - 1].lerp(road.line[k], (t - km[k - 1]) / (km[k] - km[k - 1])).normalize()
    };
    without_returns(met, BENDS_KM).iter().map(|m| Crossing { at: at(m.t), kind: kind(m.discharge_m3s), discharge_m3s: m.discharge_m3s, road: index }).collect()
}

/// The highest point, if the road climbs to it from both sides.
fn pass(land: &Land, road: &Road, index: u32) -> Option<Pass> {
    let height: Vec<f64> = road.line.iter().map(|&d| land.height(d)).collect();
    let top = (0..height.len()).max_by(|&a, &b| height[a].total_cmp(&height[b]).then(b.cmp(&a)))?;
    let reach = (PASS_REACH * (height.len() - 1) as f64 / road.km.max(1.0)) as usize;
    let lowest = |range: &[f64]| range.iter().copied().fold(f64::INFINITY, f64::min);
    let (left, right) = (lowest(&height[top.saturating_sub(reach)..=top]), lowest(&height[top..height.len().min(top + reach + 1)]));
    let rise = height[top] - left.max(right);
    (rise >= PASS_RISE).then_some(Pass { at: road.line[top], height_m: height[top] as f32, road: index })
}
