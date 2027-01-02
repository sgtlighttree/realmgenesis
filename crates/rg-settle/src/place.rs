//! Which spots become settlements, and how large they grow.

use rg_geo::DetMath;
use crate::habitat::Cell;
use crate::sites::Sites;
use crate::travel::{Travel, FAR, HOUR};
use crate::{SettleParams, Settlement, SettlementClass, SettlementId};
use rg_tectonics::grid::Grid;
use std::collections::BinaryHeap;

/// Settlements and capitals per million km² of habitable land, at density 1. By area, never by
/// cell count (V1's fix). About 120 M km² on seeds 1–3, so some 2,400 and 36.
const TOWNS_PER_MKM2: f64 = 20.0;
const CAPITALS_PER_MKM2: f64 = 0.3;
/// Share of the other settlements placed in the second round, as regional cities.
const CITY_SHARE: f64 = 0.12;
/// Rank–size slope: the r-th largest settlement has r^−0.65 of the largest one's people. Fitted
/// by us to the 60 largest cities of Chandler's lists (Reba et al. 2016): 0.58 in 1300, 0.64 in
/// 1500, 0.71 in 1700. Flatter than Zipf's 1, because a planet is many separate city systems.
pub const RANK_SIZE_SLOPE: f64 = 0.65;
/// Smaller places are villages: part of the rural population, not listed.
pub const MIN_POPULATION: f64 = 500.0;
/// How much chance matters: luck is u^−0.35 for an even random u in 0..1, so a typical cell has
/// 1.3, one in 100 has 5 and one in 1,000 has 11. (The district's people, which differ a
/// hundredfold, still decide the pattern.)
const LUCK: f64 = 0.35;
/// No two settlements are closer than this many hours on foot (1½ society cells of flat land).
pub const MIN_SPACING_H: f64 = 12.0;
/// Walking speed used to turn a wanted distance into hours, km/h.
const WALK_KMH: f64 = 4.5;
/// Towns draw on land up to this many hours away.
const REACH_H: f64 = 120.0;

/// Area that counts towards the quotas, million km²: land poorer than habitability 0.1 counts
/// partly.
fn habitable_mkm2(cells: &[Cell]) -> f64 {
    cells.iter().map(|c| c.area_km2 * c.land * (c.habitability / 0.1).min(1.0)).sum::<f64>() / 1.0e6
}

/// The planned sizes: how many settlements, how many capitals, and the largest one's people.
struct Plan {
    capitals: usize,
    count: usize,
    largest: f64,
}

fn plan(cells: &[Cell], total: f64, params: &SettleParams) -> Plan {
    let area = habitable_mkm2(cells);
    let capitals = params.capitals.unwrap_or((area * CAPITALS_PER_MKM2).round() as u32).max(1) as usize;
    // The urban population is spread over the count at density 1. Changing the density then adds
    // or removes small towns and leaves the large ones as they are.
    let urban = params.tech.urban_share() * total;
    let mut usual = ((area * TOWNS_PER_MKM2).round() as usize).max(capitals);
    let size_of_first = |n: usize| urban / (1..=n).map(|r| (r as f64).powf_det(-RANK_SIZE_SLOPE)).sum::<f64>();
    while usual > 1 && size_of_first(usual) * (usual as f64).powf_det(-RANK_SIZE_SLOPE) < MIN_POPULATION {
        usual = usual * 95 / 100;
    }
    let largest = size_of_first(usual);
    let capitals = capitals.min(usual.max(1));
    let density = if params.settlement_density.is_finite() { params.settlement_density.max(0.0) } else { 1.0 };
    let wanted = capitals + ((usual - capitals.min(usual)) as f64 * density).round() as usize;
    let supported = (largest / MIN_POPULATION).max(1.0).powf_det(1.0 / RANK_SIZE_SLOPE) as usize;
    Plan { capitals, count: wanted.min(supported.max(capitals)), largest }
}

/// A district waiting to be chosen: the best value first, then the lower node.
struct Entry {
    value: f64,
    /// Travel time to the nearest place when `value` was worked out.
    seen: u32,
    score: f64,
    node: usize,
}

impl Ord for Entry {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        self.value.total_cmp(&o.value).then(o.node.cmp(&self.node))
    }
}
impl PartialOrd for Entry {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}
impl PartialEq for Entry {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}
impl Eq for Entry {}

/// A repeatable number in 0..1 for a place (splitmix64 of the seed and the cell's id).
fn chance(seed: u64, id: SettlementId) -> f64 {
    let mut z = seed ^ (id.0 as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}

/// Choose the places and give them their populations, largest first. `density` is people per km²
/// of dry land.
pub fn settlements(grid: &Grid, cells: &[Cell], sites: &Sites, travel: &Travel, density: &[f64], total: f64, params: &SettleParams) -> Vec<Settlement> {
    if total < 1.0 {
        return Vec::new();
    }
    let plan = plan(cells, total, params);
    let id = |a: usize| SettlementId(grid.node_sample[a]);
    // Real towns also owe their place to chance: a founder, a shrine, a mine. Most spots have
    // none and a few have a lot (a Pareto tail). The luck belongs to the place, so it is the
    // same at every resolution, and clear winners make the choice robust: with near-ties, the
    // small differences between two resolutions would move every town (measured, design doc §5).
    let luck = |a: usize| (1.0 - chance(params.seed, id(a))).powf_det(-LUCK);

    // What a market here could draw on: people per km² of land in the country around. Divided by
    // the land there, so a coast isn't marked down for its sea; but land that is under `least` of
    // the area around counts as that much, so specks in the ocean stay unimportant.
    let land: Vec<f64> = cells.iter().map(|c| c.land).collect();
    let locals: Vec<f64> = (0..grid.n).map(|a| density[a] * land[a]).collect();
    let people_around = |passes: usize, least: f64| -> Vec<f64> {
        travel.spread(&locals, passes).iter().zip(travel.spread(&land, passes)).map(|(p, l)| p / l.max(least)).collect()
    };
    let around = people_around(6, 0.3);
    let land_km2: f64 = cells.iter().map(|c| c.area_km2 * c.land).sum();
    let mean = total / land_km2;
    // First the district, then the spot. A district is as good as the best spots in and around
    // it, so a river running one cell further over doesn't change the choice.
    let usable = |a: usize| sites.best[a].pull > 0.0 && cells[a].habitability > 0.0 && around[a] > 0.05 * mean;
    let best_near: Vec<f64> = (0..grid.n).map(|a| grid.neighbors(a).iter().map(|&b| sites.best[b as usize].pull).fold(sites.best[a].pull, f64::max).sqrt()).collect();
    let district = travel.spread(&best_near, 3);
    let spot_near = |a: usize| grid.neighbors(a).iter().map(|&b| b as usize).chain([a]).filter(|&b| usable(b)).max_by(|&p, &q| sites.best[p].pull.total_cmp(&sites.best[q].pull).then(q.cmp(&p)));
    let mut ranked: Vec<(f64, usize)> = (0..grid.n)
        .filter(|&a| usable(a))
        .map(|a| (around[a] * district[a] * luck(a), a))
        .collect();
    let best_first = |v: &mut Vec<(f64, usize)>| v.sort_by(|p, q| q.0.total_cmp(&p.0).then(p.1.cmp(&q.1)));
    best_first(&mut ranked);
    // A capital needs a country, not only a good site: rank by the people within a few hundred
    // km, and leave out small islands.
    let country = people_around(46, 0.6);
    let mut seats: Vec<(f64, usize)> = ranked.iter().filter(|r| country[r.1] > 0.25 * mean).map(|&(_, a)| (country[a] * district[a] * luck(a), a)).collect();
    if seats.is_empty() {
        seats = ranked.clone();
    }
    best_first(&mut seats);

    // Three rounds: capitals, regional cities, towns. Always take the best district left, where
    // every place already chosen marks down the country around it (by travel time). So towns
    // stand closer together where many people live and further apart in poor country. A soft
    // markdown, not a fixed distance with a cut-off: a cut-off turned small differences between
    // two resolutions into different towns everywhere.
    let mut dist = vec![FAR; grid.n];
    let mut places: Vec<usize> = Vec::new();
    // The luck of each place's district, which also counts for its size.
    let mut fortune: Vec<f64> = Vec::new();
    let cities = plan.capitals + ((plan.count.saturating_sub(plan.capitals)) as f64 * CITY_SHARE).round() as usize;
    let mut ends = [0usize; 3];
    for (round, &quota) in [plan.capitals.min(plan.count), cities.min(plan.count), plan.count].iter().enumerate() {
        // Hours between neighbours if the round's places were spread evenly.
        let hours = (habitable_mkm2(cells) * 1.0e6 / quota.max(1) as f64).sqrt() / WALK_KMH;
        let limit = (2.5 * hours.max(MIN_SPACING_H) * HOUR) as u32;
        // The higher power keeps capitals and cities more evenly spread than towns.
        let power = if round < 2 { 4 } else { 2 };
        let value = |score: f64, dist: u32| {
            if dist == FAR { score } else { score * (1.0 - (-(dist as f64 / (hours * HOUR)).powi_det(power)).exp_det()) }
        };
        let candidates = if round == 0 { &seats } else { &ranked };
        // Values only fall as places are added, so an entry that is still up to date when it
        // comes off the top is the best one left.
        let mut heap: BinaryHeap<Entry> = candidates.iter().map(|&(score, a)| Entry { value: value(score, dist[a]), seen: dist[a], score, node: a }).collect();
        while places.len() < quota {
            let Some(top) = heap.pop() else { break };
            let a = top.node;
            if dist[a] != top.seen {
                heap.push(Entry { value: value(top.score, dist[a]), seen: dist[a], ..top });
                continue;
            }
            // The district is chosen; now its best spot, unless that is next to another town.
            if let Some(spot) = spot_near(a).filter(|&spot| dist[spot] as f64 >= MIN_SPACING_H * HOUR) {
                places.push(spot);
                fortune.push(luck(a));
                travel.add_source(&mut dist, spot, limit);
            }
        }
        ends[round] = places.len();
    }

    // Size order: the people for whom it is the nearest market, the nearest city and the
    // nearest capital. A capital serves all three circles, a town only the first.
    let mut weight = vec![0.0f64; places.len()];
    for (&end, share) in ends.iter().zip([0.15, 0.4, 0.45]) {
        let owner = travel.nearest(&places[..end], (REACH_H * HOUR) as u32);
        for (a, &k) in owner.iter().enumerate() {
            if k != u32::MAX {
                weight[k as usize] += share * density[a] * cells[a].land * cells[a].area_km2;
            }
        }
    }
    for ((w, &a), f) in weight.iter_mut().zip(&places).zip(&fortune) {
        *w *= district[a] * f;
    }
    let mut order: Vec<usize> = (0..places.len()).collect();
    order.sort_by(|&p, &q| weight[q].total_cmp(&weight[p]).then(places[p].cmp(&places[q])));

    order
        .iter()
        .enumerate()
        .map(|(k, &i)| {
            let a = places[i];
            let spot = &sites.best[a];
            let population = (plan.largest * ((k + 1) as f64).powf_det(-RANK_SIZE_SLOPE)).round().max(1.0) as u32;
            Settlement {
                id: id(a),
                dir: spot.dir,
                population,
                rank: k as u32 + 1,
                class: SettlementClass::of(population),
                capital: i < ends[0],
                site: spot.site,
                port: spot.port,
                harbour: spot.harbour as f32,
                discharge_m3s: spot.discharge_m3s as f32,
                elevation_m: spot.height_m as f32,
                koppen: cells[a].koppen,
            }
        })
        .collect()
}
