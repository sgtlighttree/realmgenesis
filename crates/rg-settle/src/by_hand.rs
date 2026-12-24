//! Towns the user placed, moved, changed or removed.
//!
//! The generator first places its towns as if nobody had touched anything; then the edits are
//! applied. So an edit changes one town, and never the choice of the others.

use crate::sites::Sites;
use crate::{Settlement, SettlementClass, SettlementId, SettleInput, Society};
use glam::DVec3;
use rg_tectonics::grid::Grid;

/// One edit.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct HandTown {
    /// The cell it stands in; its id from now on.
    pub id: SettlementId,
    /// The generator's town it takes the place of. If that isn't there any more, the closest
    /// one within [`TOWN_REACH_KM`].
    pub instead_of: Option<SettlementId>,
    /// Where it stands (unit direction). `None` = the town is gone.
    pub at: Option<DVec3>,
    /// `None` = as the generator says; for a new town, the usual size of its neighbours.
    pub population: Option<u32>,
}

/// How far an edit looks for its town when the terrain or the settings have changed.
pub const TOWN_REACH_KM: f64 = 60.0;

pub struct Settled {
    pub society: Society,
    /// The towns as they were before the edits: what the choice of states goes by.
    pub generated: Vec<Settlement>,
    /// Moved towns: (the generator's, the one that stands for it now).
    pub moved: Vec<(SettlementId, SettlementId)>,
    /// The generator's towns that are gone although a town has their id: it stands in their cell.
    pub replaced: Vec<SettlementId>,
    /// Edits (by position) that have no place now: their town isn't there, or their spot is
    /// under water.
    pub waiting: Vec<usize>,
}

/// Which thing each edit is for now; `None` = it waits. `edits` and `things` are ids: cells.
/// The same id first, then the closest pairs; so the order of the edits doesn't matter.
pub fn places(edits: &[u64], things: &[u64], reach_rad: f64) -> Vec<Option<u64>> {
    let mut out: Vec<Option<u64>> = edits.iter().map(|e| things.contains(e).then_some(*e)).collect();
    let at = |id: u64| SettlementId(id as u32).cell_centre();
    let mut pairs: Vec<(f64, usize, u64)> = Vec::new();
    // An id that isn't a cell can only come from a damaged file. It waits like the others.
    for (i, &e) in edits.iter().enumerate().filter(|(i, e)| out[*i].is_none() && SettlementId::is_cell(**e)) {
        let near = things.iter().map(|&t| (at(e).angle_between(at(t)), i, t));
        pairs.extend(near.filter(|p| p.0 <= reach_rad));
    }
    pairs.sort_by(|p, q| p.0.total_cmp(&q.0).then(edits[p.1].cmp(&edits[q.1])).then(p.2.cmp(&q.2)));
    for (_, i, t) in pairs {
        if out[i].is_none() && !out.contains(&Some(t)) {
            out[i] = Some(t);
        }
    }
    out
}

pub(crate) fn apply(input: &SettleInput, grid: &Grid, sites: &Sites, society: Society, edits: &[HandTown]) -> Settled {
    let mut society = society;
    let generated = society.settlements.clone();
    let mut waiting = Vec::new();
    let ids: Vec<u64> = generated.iter().map(|s| s.id.0 as u64).collect();
    // Which town each edit stands for: the one it names or, for a new town, one that the
    // generator has put into the same cell since and that no other edit speaks of.
    let mut found = vec![None; edits.len()];
    let naming: Vec<usize> = (0..edits.len()).filter(|&k| edits[k].instead_of.is_some()).collect();
    let named: Vec<u64> = naming.iter().filter_map(|&k| edits[k].instead_of).map(|id| id.0 as u64).collect();
    for (&k, place) in naming.iter().zip(places(&named, &ids, TOWN_REACH_KM * 1000.0 / input.radius_m)) {
        found[k] = place;
    }
    for (k, e) in edits.iter().enumerate().filter(|(_, e)| e.instead_of.is_none()) {
        let here = e.id.0 as u64;
        found[k] = (ids.contains(&here) && !found.contains(&Some(here))).then_some(here);
    }
    let find = |id: u64| generated.iter().find(|s| s.id.0 as u64 == id);

    let mut lost: Vec<SettlementId> = Vec::new();
    let mut placed: Vec<Settlement> = Vec::new();
    let mut moved = Vec::new();
    let mut in_place: Vec<SettlementId> = Vec::new();
    for (k, e) in edits.iter().enumerate() {
        let old = found[k].and_then(find);
        let Some(at) = e.at else {
            match old {
                Some(s) => lost.push(s.id),
                None => waiting.push(k),
            }
            continue;
        };
        let ok = SettlementId::is_cell(e.id.0 as u64) && at.is_finite() && at.length_squared() > 0.5 && !placed.iter().any(|p| p.id == e.id);
        let Some(spot) = ok.then(|| sites.near(at)).flatten() else {
            waiting.push(k);
            continue;
        };
        lost.extend(old.map(|s| s.id));
        in_place.extend(old.map(|s| s.id).filter(|&id| id == e.id));
        moved.extend(old.filter(|s| s.id != e.id).map(|s| (s.id, e.id)));
        let population = e.population.or(old.map(|s| s.population)).unwrap_or_else(|| usual_size(&generated, at)).max(1);
        placed.push(Settlement {
            id: e.id,
            dir: at,
            population,
            rank: 0, // below
            class: SettlementClass::of(population),
            capital: old.is_some_and(|s| s.capital),
            site: spot.site,
            port: spot.port,
            harbour: spot.harbour as f32,
            discharge_m3s: spot.discharge_m3s as f32,
            elevation_m: spot.height_m as f32,
            koppen: sites.koppen[grid.sample_node[e.id.index()] as usize],
        });
    }
    let replaced = generated.iter().map(|s| s.id).filter(|id| placed.iter().any(|p| p.id == *id) && !in_place.contains(id)).collect();
    // Where a town by hand stands, another one can't: it is the same place.
    let taken = |s: &Settlement| lost.contains(&s.id) || placed.iter().any(|p| p.id == s.id);
    let people = |v: &[Settlement]| v.iter().map(|s| s.population as f64).sum::<f64>();
    let before = people(&society.settlements);
    let kept: Vec<Settlement> = society.settlements.iter().filter(|s| !taken(s)).copied().collect();
    // Towns the edits don't change stay where they are in the list, also among equals.
    let place_of = |s: &Settlement| generated.iter().position(|g| g.id == s.id).unwrap_or(usize::MAX);
    let mut all: Vec<Settlement> = kept.into_iter().chain(placed).collect();
    all.sort_by_key(|s| (std::cmp::Reverse(s.population), place_of(s), s.id));
    for (k, s) in all.iter_mut().enumerate() {
        s.rank = k as u32 + 1;
    }
    society.total_population += people(&all) - before;
    society.settlements = all;
    Settled { society, generated, moved, replaced, waiting }
}

/// The middle size of the nearest nine towns that aren't capitals.
fn usual_size(towns: &[Settlement], at: DVec3) -> u32 {
    let mut near: Vec<&Settlement> = towns.iter().filter(|t| !t.capital).collect();
    near.sort_by(|p, q| p.dir.distance_squared(at).total_cmp(&q.dir.distance_squared(at)));
    let mut sizes: Vec<u32> = near.iter().take(9).map(|t| t.population).collect();
    sizes.sort_unstable();
    sizes.get(sizes.len() / 2).copied().unwrap_or(2_000)
}
