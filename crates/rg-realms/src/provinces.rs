//! Provinces: every state divided among its larger towns.
//! Design: `docs/design/alive-world-roads-and-provinces.md` §5.
//!
//! Each seat spreads over the land of its own state, held up by rivers and crests, as states are
//! by `states.rs`. Together the provinces of a state cover it exactly.

use crate::edits::{open_start, paint_locks};
use crate::flood::{flood, Rules, Sail, FAR, FREE};
use crate::ground::{Ground, Step};
use crate::relax::{absorb, pieces, relax, Landmasses, Piece};
use crate::{Paint, Province, ProvinceId, ProvinceKind, State, Town, NOBODY};
use glam::DVec3;

/// One province for this much land. Own choice: the size of Austria or of a large French region.
const LAND_KM2: f64 = 80_000.0;
/// Towns below this many people don't rule a province.
const SEAT_PEOPLE: u32 = 5_000;
/// Seats keep this share of their mean spacing from each other.
const APART: f64 = 0.6;
/// A province with at least this share of its land borders against foreigners or nobody's land
/// is a march.
const MARCH: f64 = 0.45;

/// Less than this share of a province lies in its body when it is only a ribbon (`ribbons`).
const BODY: f64 = 0.6;
/// How often towns whose province came out as a ribbon are replaced by others.
const TRIES: usize = 4;

/// The provinces, those of one state together with the state's own seat first, and the province
/// of each cell ([`NOBODY`] where no state rules).
pub fn provinces(ground: &Ground, towns: &[Town], states: &[State], state_of: &[u16], paint: &[Paint<ProvinceId>]) -> (Vec<Province>, Vec<u16>) {
    let is_seat = |id: u32| states.iter().any(|s| s.id.0 == id);
    let mut passed: Vec<u32> = Vec::new();
    // Judged without the paint: otherwise land painted for one province could end its neighbour.
    for _ in 0..TRIES {
        let (list, owner) = divide(ground, towns, states, state_of, &[], &passed);
        let before = passed.len();
        passed.extend(ribbons(ground, &list, state_of, &owner).into_iter().filter(|&id| !is_seat(id)));
        if passed.len() == before && paint.is_empty() {
            return (list, owner);
        }
        if passed.len() == before {
            break;
        }
    }
    divide(ground, towns, states, state_of, paint, &passed)
}

/// Seats whose province is mostly one or two cells wide: a strip that is left between two larger
/// neighbours, along a river for example. A narrow coast or island isn't meant, so only the land
/// of the same state counts.
fn ribbons(ground: &Ground, list: &[Province], state_of: &[u16], owner: &[u16]) -> Vec<u32> {
    let grid = ground.grid;
    let near = |a: usize| grid.neighbors(a).iter().map(|&b| b as usize);
    let inner: Vec<bool> = (0..grid.n).map(|a| owner[a] != NOBODY && near(a).all(|b| !ground.cells[b].is_land || state_of[b] != state_of[a] || owner[b] == owner[a])).collect();
    let mut cells = vec![[0u32; 2]; list.len()];
    for a in (0..grid.n).filter(|&a| owner[a] != NOBODY) {
        let body = inner[a] || near(a).any(|b| inner[b] && owner[b] == owner[a]);
        cells[owner[a] as usize][0] += 1;
        cells[owner[a] as usize][1] += u32::from(body);
    }
    list.iter().zip(cells).filter(|(_, [all, body])| (*body as f64) < BODY * *all as f64).map(|(p, _)| p.id.0).collect()
}

/// `passed`: towns that don't become seats.
fn divide(ground: &Ground, towns: &[Town], states: &[State], state_of: &[u16], paint: &[Paint<ProvinceId>], passed: &[u32]) -> (Vec<Province>, Vec<u16>) {
    let grid = ground.grid;
    let is_held = |a: usize| ground.cells[a].is_land && state_of[a] != NOBODY;
    let node = |id: u32| grid.sample_node[id as usize] as usize;
    // What hand edits say of each cell: a position in `named`.
    let mut named: Vec<ProvinceId> = paint.iter().filter_map(|p| p.to.owner()).collect();
    named.sort_unstable();
    named.dedup();
    let painted = paint_locks(ground, paint, |id| named.binary_search(&id).expect("listed") as u16);
    let (parts, part_of) = pieces(ground, |a| is_held(a).then_some(state_of[a]));

    // The seat of a state never rules a province of another one, even if paint has put it there.
    let is_seat = |t: &Town| states.iter().any(|s| s.id.0 == t.id);
    let towns: Vec<&Town> = towns.iter().filter(|t| !t.gone && !is_seat(t)).collect();

    let mut list: Vec<Province> = Vec::new();
    for (k, s) in states.iter().enumerate() {
        let free: Vec<&Town> = towns.iter().copied().filter(|t| !passed.contains(&t.id)).collect();
        let seats = seats(ground, &free, k as u16, s, state_of, &parts, &part_of);
        // Paint over a seat ends its province; paint of a province that isn't there founds it.
        let gone = |id: u32| painted[node(id)] != FREE && named.get(painted[node(id)] as usize) != Some(&ProvinceId(id));
        let mut mine: Vec<(u32, DVec3)> = seats.iter().copied().filter(|s| !gone(s.0)).collect();
        for t in towns.iter().filter(|t| named.binary_search(&ProvinceId(t.id)).is_ok()) {
            if state_of[node(t.id)] == k as u16 && !gone(t.id) && !mine.iter().any(|m| m.0 == t.id) {
                mine.push((t.id, t.dir));
            }
        }
        if mine.is_empty() {
            mine.push((s.id.0, s.seat));
        }
        let province = |(id, seat): (u32, DVec3)| Province { id: ProvinceId(id), seat, state: k as u16, kind: ProvinceKind::Plain, land_km2: 0.0, people: 0.0, parts: 0 };
        list.extend(mine.into_iter().map(province));
    }

    // The same edits as positions in `list`; those that reach into another state count for nothing.
    let index: Vec<u16> = named.iter().map(|id| list.iter().position(|p| p.id == *id).map_or(FREE, |k| k as u16)).collect();
    let mut locks: Vec<u16> = painted.iter().map(|&p| index.get(p as usize).copied().unwrap_or(FREE)).collect();
    for (a, lock) in locks.iter_mut().enumerate() {
        if *lock != FREE && !(is_held(a) && list[*lock as usize].state == state_of[a]) {
            *lock = FREE;
        }
    }
    // A state that lost its seat to paint still has a first province: it starts on open land.
    let seat_of: Vec<usize> = list
        .iter()
        .enumerate()
        .map(|(k, p)| {
            let seat = node(p.id.0);
            if is_held(seat) && state_of[seat] == p.state { seat } else { open_seat(ground, state_of, p.state, k as u16, &locks, seat) }
        })
        .collect();

    // The land right around a seat belongs to it, unless another seat is as near.
    let mut around = vec![FREE; grid.n];
    for (k, &seat) in seat_of.iter().enumerate() {
        for &b in grid.neighbors(seat) {
            let b = b as usize;
            let mine = is_held(b) && state_of[b] == list[k].state && (locks[b] == FREE || locks[b] == k as u16);
            if mine && !seat_of.contains(&b) {
                around[b] = if around[b] == FREE { k as u16 } else { NOBODY };
            }
        }
    }
    let ring = |a: usize| Some(around[a]).filter(|&o| o != FREE && o != NOBODY);

    let walk = |o: u16, a: usize, b: usize, step: &Step| {
        if state_of[b] != list[o as usize].state {
            return f64::INFINITY;
        }
        step.walk_h as f64 * 0.5 * (ground.cells[a].wander + ground.cells[b].wander) + step.cross_h as f64
    };
    // By boat only where land doesn't lead there.
    let sail = |_: u16| Sail { embark_h: 60.0, h_per_km: 1.0 / 8.0, hop_km: 600.0 };
    let may_enter = |o: u16, a: usize| !ground.cells[a].is_land || state_of[a] == list[o as usize].state && (locks[a] == FREE || locks[a] == o);
    let mut sources: Vec<(usize, u16)> = seat_of.iter().enumerate().map(|(k, &a)| (a, k as u16)).collect();
    sources.extend((0..grid.n).filter_map(|a| Some((a, ring(a)?))));
    let spread = flood(ground, &sources, &Rules { walk: &walk, sail: &sail, limit_h: 1e6, may_enter: Some(&may_enter) });

    let mut owner = spread.owner;
    let mut fixed: Vec<bool> = locks.iter().map(|&l| l != FREE).collect();
    for a in 0..grid.n {
        if !is_held(a) {
            owner[a] = NOBODY;
        } else if fixed[a] {
            owner[a] = locks[a];
        } else if spread.time[a] == FAR {
            // An island too far out, or land cut off by paint: the closest seat of its state.
            let far = |k: &usize| list[*k].seat.distance_squared(grid.dir[a]);
            let near = (0..list.len()).filter(|&k| list[k].state == state_of[a]).min_by(|p, q| far(p).total_cmp(&far(q)));
            owner[a] = near.map_or(NOBODY, |k| k as u16);
        }
    }
    let by_hand = fixed.clone();
    for (k, &a) in seat_of.iter().enumerate() {
        (owner[a], fixed[a]) = (k as u16, true);
    }
    for a in 0..grid.n {
        if let Some(k) = ring(a) {
            (owner[a], fixed[a]) = (k, true);
        }
    }
    relax(ground, &mut owner, &fixed, 15, Some(state_of));
    absorb(ground, &mut owner, Some(state_of), |p| {
        // Nobody's land stays as it is; so does a whole island.
        let whole = |p: &Piece| parts[part_of[p.cells[0] as usize] as usize].cells.len() == p.cells.len();
        p.owner == NOBODY || whole(p) || p.cells.contains(&(seat_of[p.owner as usize] as u32)) || p.cells.iter().any(|&a| by_hand[a as usize])
    });
    summarise(ground, &mut list, &owner, states);
    (list, owner)
}

/// The towns that rule provinces of one state, as (id, place), its own seat first. `towns`: those
/// that are no state's seat.
fn seats(ground: &Ground, towns: &[&Town], k: u16, s: &State, state_of: &[u16], parts: &[Piece], part_of: &[u32]) -> Vec<(u32, DVec3)> {
    let node = |id: u32| ground.grid.sample_node[id as usize] as usize;
    let mut mine: Vec<&Town> = towns.iter().copied().filter(|t| t.population >= SEAT_PEOPLE && state_of[node(t.id)] == k).collect();
    mine.sort_by_key(|t| (std::cmp::Reverse(t.population), t.id));
    let count = ((s.land_km2 / LAND_KM2).round() as usize).clamp(1, mine.len() + 1);
    let apart = APART * (s.land_km2 / count as f64).sqrt() / ground.radius_km;
    let mut out = vec![(s.id.0, s.seat)];
    for t in &mine {
        if out.len() < count && out.iter().all(|o| o.1.angle_between(t.dir) >= apart) {
            out.push((t.id, t.dir));
        }
    }
    // Land across the water with a town of its own has a province of its own.
    let part = |id: u32| part_of[node(id)];
    for (i, _) in parts.iter().enumerate().filter(|p| p.1.owner == k) {
        if !out.iter().any(|o| part(o.0) == i as u32) {
            out.extend(mine.iter().find(|t| part(t.id) == i as u32).map(|t| (t.id, t.dir)));
        }
    }
    out
}

/// The closest cell of this state to `start` that paint leaves open to the province.
fn open_seat(ground: &Ground, state_of: &[u16], state: u16, province: u16, locks: &[u16], start: usize) -> usize {
    let here: Vec<u16> = (0..locks.len()).map(|a| if state_of[a] == state { locks[a] } else { NOBODY }).collect();
    open_start(ground, &here, province, start)
}

/// Land, people and what to call each one.
fn summarise(ground: &Ground, list: &mut [Province], owner: &[u16], states: &[State]) {
    let (all, _) = pieces(ground, |a| (ground.cells[a].is_land && owner[a] != NOBODY).then_some(owner[a]));
    let lands = Landmasses::new(ground);
    let lord = |p: &Province| states[p.state as usize].overlord.unwrap_or(p.state);
    let lords: Vec<u16> = list.iter().map(lord).collect();
    let mut islands = vec![true; list.len()];
    // Steps over the border: to anybody, and to foreigners or nobody's land.
    let mut steps = vec![[0u32; 2]; list.len()];
    for piece in &all {
        let k = piece.owner as usize;
        islands[k] &= lands.is_whole(piece);
        list[k].parts += 1;
        for &a in &piece.cells {
            list[k].land_km2 += ground.cells[a as usize].land_km2;
            list[k].people += ground.cells[a as usize].people;
            for &b in ground.grid.neighbors(a as usize) {
                let o = owner[b as usize];
                if ground.cells[b as usize].is_land && o != piece.owner {
                    steps[k][0] += 1;
                    steps[k][1] += u32::from(lords.get(o as usize) != Some(&lords[k]));
                }
            }
        }
    }
    for (k, p) in list.iter_mut().enumerate() {
        p.kind = if p.id.0 == states[p.state as usize].id.0 {
            ProvinceKind::Crownland
        } else if islands[k] {
            ProvinceKind::Island
        } else if steps[k][1] as f64 >= MARCH * steps[k][0].max(1) as f64 {
            ProvinceKind::March
        } else {
            ProvinceKind::Plain
        };
    }
}
