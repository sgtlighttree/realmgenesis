//! Which spots become settlements, and how large they grow.

use crate::habitat::Cell;
use crate::sites::Sites;
use crate::travel::{Travel, FAR, HOUR};
use crate::{SettleParams, Settlement, SettlementClass, SettlementId};
use rg_tectonics::grid::Grid;

/// Settlements and capitals per million km² of habitable land, at density 1. By area, never by
/// cell count (V1's fix). About 90 M km² on an Earth-like planet, so some 2,000 and 35.
const TOWNS_PER_MKM2: f64 = 25.0;
const CAPITALS_PER_MKM2: f64 = 0.4;
/// Share of the other settlements placed in the second round, as regional cities.
const CITY_SHARE: f64 = 0.12;
/// Rank–size slope: the r-th largest settlement has r^−0.65 of the largest one's people. Fitted
/// by us to the 60 largest cities of Chandler's lists (Reba et al. 2016): 0.58 in 1300, 0.64 in
/// 1500, 0.71 in 1700. Flatter than Zipf's 1, because a planet is many separate city systems.
pub const RANK_SIZE_SLOPE: f64 = 0.65;
/// Smaller places are villages: part of the rural population, not listed.
pub const MIN_POPULATION: f64 = 500.0;
/// No two settlements are closer than this many hours on foot (1½ society cells of flat land).
pub const MIN_SPACING_H: f64 = 12.0;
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
    let size_of_first = |n: usize| urban / (1..=n).map(|r| (r as f64).powf(-RANK_SIZE_SLOPE)).sum::<f64>();
    while usual > 1 && size_of_first(usual) * (usual as f64).powf(-RANK_SIZE_SLOPE) < MIN_POPULATION {
        usual = usual * 95 / 100;
    }
    let largest = size_of_first(usual);
    let capitals = capitals.min(usual.max(1));
    let density = if params.settlement_density.is_finite() { params.settlement_density.max(0.0) } else { 1.0 };
    let wanted = capitals + ((usual - capitals.min(usual)) as f64 * density).round() as usize;
    let supported = (largest / MIN_POPULATION).max(1.0).powf(1.0 / RANK_SIZE_SLOPE) as usize;
    Plan { capitals, count: wanted.min(supported.max(capitals)), largest }
}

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

    // What a market here could draw on: people per km² of the country around (land and sea).
    let around = travel.spread(&(0..grid.n).map(|a| density[a] * cells[a].land).collect::<Vec<_>>(), 6);
    let land_km2: f64 = cells.iter().map(|c| c.area_km2 * c.land).sum();
    let mean = total / land_km2;
    let mut ranked: Vec<(f64, usize)> = (0..grid.n)
        .filter(|&a| sites.best[a].pull > 0.0 && cells[a].habitability > 0.0 && around[a] > 0.05 * mean)
        .map(|a| (around[a] * sites.best[a].pull * (0.95 + 0.1 * chance(params.seed, id(a))), a))
        .collect();
    ranked.sort_by(|p, q| q.0.total_cmp(&p.0).then(p.1.cmp(&q.1)));

    // Three rounds: capitals, regional cities, towns. Each takes the best places that are far
    // enough (in travel time) from everything already placed; if it runs out of places, the
    // distance shrinks. Towns stand closer together in crowded country.
    let crowding: Vec<f64> = around.iter().map(|&d| (2.0 * mean / d.max(1e-9)).sqrt().clamp(0.6, 1.8)).collect();
    let mut dist = vec![FAR; grid.n];
    let mut places: Vec<usize> = Vec::new();
    let cities = plan.capitals + ((plan.count.saturating_sub(plan.capitals)) as f64 * CITY_SHARE).round() as usize;
    let mut ends = [0usize; 3];
    for (round, &quota) in [plan.capitals.min(plan.count), cities.min(plan.count), plan.count].iter().enumerate() {
        let km = (habitable_mkm2(cells) * 1.0e6 / quota.max(1) as f64).sqrt();
        let mut hours = 0.9 * km / 4.5;
        while places.len() < quota {
            // Times beyond this never matter again: later distances are only shorter.
            let limit = (1.8 * hours.max(MIN_SPACING_H) * HOUR) as u32;
            for &(_, a) in &ranked {
                if places.len() >= quota {
                    break;
                }
                let need = (hours * crowding[a]).max(MIN_SPACING_H) * HOUR;
                if dist[a] as f64 >= need {
                    places.push(a);
                    travel.add_source(&mut dist, a, limit);
                }
            }
            if hours * 1.8 <= MIN_SPACING_H {
                break; // the planet is full
            }
            hours *= 0.87;
        }
        ends[round] = places.len();
    }

    // Size order: the people for whom it is the nearest market, the nearest city and the
    // nearest capital. A capital serves all three circles, a town only the first.
    let mut weight = vec![0.0f64; places.len()];
    for (&end, share) in ends.iter().zip([0.15, 0.35, 0.5]) {
        let owner = travel.nearest(&places[..end], (REACH_H * HOUR) as u32);
        for (a, &k) in owner.iter().enumerate() {
            if k != u32::MAX {
                weight[k as usize] += share * density[a] * cells[a].land * cells[a].area_km2;
            }
        }
    }
    for (w, &a) in weight.iter_mut().zip(&places) {
        *w *= sites.best[a].pull.sqrt();
    }
    let mut order: Vec<usize> = (0..places.len()).collect();
    order.sort_by(|&p, &q| weight[q].total_cmp(&weight[p]).then(places[p].cmp(&places[q])));

    order
        .iter()
        .enumerate()
        .map(|(k, &i)| {
            let a = places[i];
            let spot = &sites.best[a];
            let population = (plan.largest * ((k + 1) as f64).powf(-RANK_SIZE_SLOPE)).round().max(1.0) as u32;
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
