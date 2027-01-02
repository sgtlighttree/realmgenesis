//! States: seats, the land each can hold, vassals.

use rg_geo::DetMath;
use crate::edits::{add_claims, open_start, paint_locks, Edits};
use crate::flood::{flood, Rules, Sail, FAR, FREE};
use crate::ground::{Country, Ground, Step};
use crate::relax::{absorb, pieces, relax, Landmasses};
use crate::{Culture, Detached, RealmParams, State, StateId, Town, WayOfLife, NOBODY};
use glam::DVec3;
use rg_tectonics::util::smoothstep;

/// How far an ordinary state can hold land, travel hours from its seat (at [`RealmParams::reach`] 1).
const REACH_H: f64 = 480.0;
/// Lesser seats keep at least this far from every other seat, travel hours.
const SEAT_SPACING_H: f64 = 110.0;
/// A state enclosed by one neighbour along this share of its land borders, with at most this
/// share of that neighbour's people, is its vassal.
const VASSAL_BORDER: f64 = 0.45;
const VASSAL_PEOPLE: f64 = 0.2;

fn ground_factor(country: Country) -> f64 {
    match country {
        Country::Temperate => 1.0,
        Country::Grass => 1.1,
        Country::Taiga | Country::Jungle => 1.5,
        Country::Desert => 1.8,
        Country::Tundra => 2.5,
        Country::Ice => 6.0,
    }
}

pub fn states(ground: &Ground, towns: &[Town], cultures: &[Culture], culture_of: &[u16], params: &RealmParams, edits: &Edits) -> (Vec<State>, Vec<u16>) {
    let grid = ground.grid;
    let mut list = seats(ground, towns, culture_of, params, edits);
    let index = |id: StateId| list.iter().position(|s| s.id == id).expect("named states are founded") as u16;
    let mut locks = paint_locks(ground, &edits.state_paint, index);
    add_claims(ground, &edits.claims, towns, |s| list[s as usize].seat, index, &mut locks);
    // Where each state's rule starts from: its seat or, if a hand edit gave that away, the
    // closest land still open to it. (Otherwise one brush stroke over a capital would wipe out
    // the whole state.)
    let mut seat_of: Vec<usize> = list
        .iter()
        .enumerate()
        .map(|(k, s)| open_start(ground, &locks, k as u16, grid.sample_node[s.id.0 as usize] as usize))
        .collect();

    let people = ground.smooth(|c| c.people, 3);
    let land = ground.smooth(|c| c.land_km2, 3);
    let density: Vec<f64> = people.iter().zip(&land).map(|(p, l)| if *l > 0.0 { p / l } else { 0.0 }).collect();
    let walk = |o: u16, a: usize, b: usize, step: &Step| {
        let (p, q, s) = (&ground.cells[a], &ground.cells[b], &list[o as usize]);
        let country = 0.5 * (ground_factor(p.country) + ground_factor(q.country));
        let foreign = if culture_of[b] == s.culture || culture_of[b] == NOBODY { 1.0 } else { 1.5 };
        // A line between two cultures holds a border like a river does.
        let parting = if culture_of[a] == s.culture && culture_of[b] != s.culture && culture_of[b] != NOBODY { 25.0 } else { 0.0 };
        // Nobody to tax, nobody to garrison: land is hard to hold where few people live.
        let empty = 1.0 + 3.0 * (1.0 - smoothstep(0.05, 1.0, density[b]));
        (step.walk_h as f64 * country * foreign * empty * 0.5 * (p.wander + q.wander) + step.cross_h as f64 + parting) / s.strength
    };
    let sail = |o: u16| {
        let s = &list[o as usize];
        let seafaring = cultures.get(s.culture as usize).is_some_and(|c| c.way == WayOfLife::Seafarers);
        let (embark_h, hop_km) = if seafaring { (15.0, 600.0) } else { (40.0, 250.0) };
        Sail { embark_h: embark_h / s.strength, h_per_km: 1.0 / (8.0 * s.strength), hop_km }
    };
    let sources: Vec<(usize, u16)> = seat_of.iter().enumerate().map(|(k, &a)| (a, k as u16)).collect();
    let may_enter = |o: u16, a: usize| locks[a] == FREE || locks[a] == o;
    let rules = Rules { walk: &walk, sail: &sail, limit_h: REACH_H * params.reach, may_enter: Some(&may_enter) };
    let mut owner = if params.generated { flood(ground, &sources, &rules).owner } else { vec![NOBODY; grid.n] };
    let mut fixed: Vec<bool> = locks.iter().map(|&l| l != FREE).collect();
    for a in 0..grid.n {
        if fixed[a] {
            owner[a] = locks[a];
        }
        if !ground.cells[a].is_land {
            owner[a] = NOBODY;
        }
    }
    let painted = fixed.clone();
    if params.generated {
        // A seat holds its own cell, unless a hand edit took that away.
        for (k, &a) in seat_of.iter().enumerate() {
            if !painted[a] {
                owner[a] = k as u16;
                fixed[a] = true;
            }
        }
        relax(ground, &mut owner, &fixed, 15, None);
        let lands = Landmasses::new(ground);
        absorb(ground, &mut owner, None, |p| {
            let by_hand = p.cells.iter().any(|&a| painted[a as usize]);
            if by_hand || lands.is_whole(p) {
                return true;
            }
            if p.owner == NOBODY {
                return p.cells.len() >= 40;
            }
            // Joined to its seat, or a real foothold overseas.
            let seat = seat_of[p.owner as usize];
            p.cells.contains(&(seat as u32)) || lands.of[p.cells[0] as usize] != lands.of[seat] && p.cells.len() >= 12
        });
    }
    if params.generated {
        drop_specks(ground, &mut list, &mut owner, &mut seat_of, &painted, edits);
    }
    summarise(ground, &mut list, &owner, &seat_of, &painted);
    vassals(ground, &mut list, &owner, cultures);
    (list, owner)
}

/// Found the states: every capital, lesser seats between them, and states that only an edit names.
/// The seats are chosen as if nobody had edited anything; then the edits take some away and add
/// others. So an edit changes the country around it and nothing on the other side of the world.
fn seats(ground: &Ground, towns: &[Town], culture_of: &[u16], params: &RealmParams, edits: &Edits) -> Vec<State> {
    let grid = ground.grid;
    let node = |id: u32| grid.sample_node[id as usize] as usize;
    let capitals: Vec<(&Town, u32)> = towns.iter().filter(|t| t.capital).filter_map(|t| Some((t, t.generated?))).collect();
    let mut sizes: Vec<f64> = capitals.iter().map(|t| t.1 as f64).collect();
    sizes.sort_by(f64::total_cmp);
    let ordinary = sizes.get(sizes.len() / 2).copied().unwrap_or(1.0).max(1.0);
    let found = |id: u32, seat: DVec3, population: f64, great: bool| {
        let size = (population.max(500.0) / ordinary).powf_det(0.25).clamp(0.4, 1.6);
        let luck = (0.3 * ground.luck(grid.dir[node(id)], 5)).exp_det();
        State {
            id: StateId(id),
            moved_from: None,
            seat,
            culture: culture_of[node(id)],
            great,
            strength: size * luck * if great { 1.0 } else { 0.55 },
            land_km2: 0.0,
            people: 0.0,
            overlord: None,
            detached: Vec::new(),
        }
    };

    let mut out: Vec<State> = Vec::new();
    if params.generated {
        out.extend(capitals.iter().map(|(t, _)| found(t.id, t.dir, t.population as f64, true)));
        let count = (capitals.len() as f64 * params.lesser_states.max(0.0)).round() as usize;
        // Travel time to the nearest seat so far.
        let mut near = vec![FAR; grid.n];
        let walk = |_: u16, _: usize, _: usize, step: &Step| step.walk_h as f64 + 0.5 * step.cross_h as f64;
        let boat = |_| Sail { embark_h: 20.0, h_per_km: 1.0 / 8.0, hop_km: 300.0 };
        let rules = Rules { walk: &walk, sail: &boat, limit_h: 4.0 * SEAT_SPACING_H, may_enter: None };
        let mark = |near: &mut [u32], a: usize| {
            for (n, t) in near.iter_mut().zip(flood(ground, &[(a, 0)], &rules).time) {
                *n = (*n).min(t);
            }
        };
        for (t, _) in &capitals {
            mark(&mut near, node(t.id));
        }
        // Independence is mostly luck and distance from the great; size helps a little.
        let mut rest: Vec<(f64, &Town)> = towns
            .iter()
            .filter(|t| !t.capital)
            .filter_map(|t| Some((0.35 * (t.generated?.max(1) as f64).ln_det() + 0.7 * ground.luck(grid.dir[node(t.id)], 6), t)))
            .collect();
        for _ in 0..count {
            let score = |s: f64, t: &Town| {
                let hours = near[node(t.id)] as f64 / 3600.0;
                if hours < SEAT_SPACING_H { f64::MIN } else { s + 2.5 * smoothstep(1.0, 3.5, hours / SEAT_SPACING_H) }
            };
            let best = (0..rest.len()).max_by(|&p, &q| score(rest[p].0, rest[p].1).total_cmp(&score(rest[q].0, rest[q].1)).then(rest[q].1.id.cmp(&rest[p].1.id)));
            let Some(k) = best.filter(|&k| score(rest[k].0, rest[k].1) > f64::MIN) else { break };
            let (_, t) = rest.swap_remove(k);
            out.push(found(t.id, t.dir, t.population as f64, false));
            mark(&mut near, node(t.id));
        }
    }
    // A seat that was moved rules from its new place. One that was taken away rules no more, also
    // when another town stands there now.
    let now = |s: State| match towns.iter().find(|t| t.instead_of == Some(s.id.0)) {
        Some(t) => Some(State { moved_from: Some(s.id), ..found(t.id, t.dir, t.population as f64, s.great) }),
        None => (!towns.iter().any(|t| t.gone && t.id == s.id.0)).then_some(s),
    };
    let mut out: Vec<State> = out.into_iter().filter_map(now).collect();
    out.retain(|s| !edits.dissolved.contains(&s.id));
    // States that an edit names although nothing founded them. The id is the seat.
    let mut named: Vec<u32> = edits.named_states().map(|s| s.0).collect();
    named.sort_unstable();
    named.dedup();
    for id in named {
        if !out.iter().any(|s| s.id.0 == id) {
            let town = towns.iter().find(|t| t.id == id && !t.gone);
            let state = found(id, town.map_or(grid.dir[node(id)], |t| t.dir), town.map_or(0.0, |t| t.population as f64), town.is_some_and(|t| t.capital));
            out.push(State { moved_from: town.and_then(|t| t.instead_of.or(t.first)).map(StateId), ..state });
        }
    }
    out
}

/// A lesser state squeezed down to less than this many cells, and not alone on its island,
/// loses its independence.
const SPECK_CELLS: usize = 8;

fn drop_specks(ground: &Ground, list: &mut Vec<State>, owner: &mut [u16], seat_of: &mut Vec<usize>, painted: &[bool], edits: &Edits) {
    let lands = Landmasses::new(ground);
    let (all, piece_of) = pieces(ground, |a| (ground.cells[a].is_land && owner[a] != NOBODY).then_some(owner[a]));
    let stays: Vec<bool> = (0..list.len())
        .map(|k| {
            let home = piece_of[seat_of[k]];
            list[k].great || edits.names(list[k].id) || home != u32::MAX && (all[home as usize].cells.len() >= SPECK_CELLS || lands.is_whole(&all[home as usize]))
        })
        .collect();
    let gone = |o: u16| o != NOBODY && !stays[o as usize];
    // All that the lost states held goes to whoever surrounds it.
    for piece in all.iter().filter(|p| gone(p.owner)) {
        debug_assert!(!piece.cells.iter().any(|&a| painted[a as usize]), "painted states stay");
        let mut touch = std::collections::BTreeMap::<u16, usize>::new();
        for &b in piece.cells.iter().flat_map(|&a| ground.grid.neighbors(a as usize)) {
            if ground.cells[b as usize].is_land && !gone(owner[b as usize]) {
                *touch.entry(owner[b as usize]).or_default() += 1;
            }
        }
        let to = touch.iter().max_by_key(|t| (*t.1, std::cmp::Reverse(*t.0))).map_or(NOBODY, |t| *t.0);
        piece.cells.iter().for_each(|&a| owner[a as usize] = to);
    }
    // Close the gaps in the list.
    let mut next = 0;
    let index: Vec<u16> = stays.iter().map(|&s| if s { next += 1; next - 1 } else { NOBODY }).collect();
    owner.iter_mut().filter(|o| **o != NOBODY).for_each(|o| *o = index[*o as usize]);
    let mut k = 0;
    list.retain(|_| { k += 1; stays[k - 1] });
    k = 0;
    seat_of.retain(|_| { k += 1; stays[k - 1] });
}

/// Add up land and people, and list the parts that land doesn't join to the seat.
fn summarise(ground: &Ground, list: &mut [State], owner: &[u16], seat_of: &[usize], painted: &[bool]) {
    let (all, piece_of) = pieces(ground, |a| (ground.cells[a].is_land && owner[a] != NOBODY).then_some(owner[a]));
    for (k, piece) in all.iter().enumerate() {
        let state = &mut list[piece.owner as usize];
        let land_km2: f64 = piece.cells.iter().map(|&a| ground.cells[a as usize].land_km2).sum();
        state.land_km2 += land_km2;
        state.people += piece.cells.iter().map(|&a| ground.cells[a as usize].people).sum::<f64>();
        if piece_of[seat_of[piece.owner as usize]] != k as u32 {
            let a = piece.cells[0] as usize;
            state.detached.push(Detached {
                cell: ground.grid.node_sample[a],
                dir: ground.grid.dir[a],
                land_km2,
                by_hand: piece.cells.iter().any(|&a| painted[a as usize]),
            });
        }
    }
}

/// A small state in the arms of a large one of its own culture's family is its vassal.
fn vassals(ground: &Ground, list: &mut [State], owner: &[u16], cultures: &[Culture]) {
    let n = list.len();
    // Shared border of each pair, counted in steps; the last column is land nobody holds.
    let mut shared = vec![0u32; n * (n + 1)];
    for a in 0..owner.len() {
        if owner[a] == NOBODY {
            continue;
        }
        for &b in ground.grid.neighbors(a) {
            if owner[b as usize] != owner[a] && ground.cells[b as usize].is_land {
                shared[owner[a] as usize * (n + 1) + (owner[b as usize] as usize).min(n)] += 1;
            }
        }
    }
    let family = |s: &State| cultures.get(s.culture as usize).map(|c| c.family);
    // Largest first, so that an overlord is settled before its vassals: no chains.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&p, &q| list[q].people.total_cmp(&list[p].people).then(p.cmp(&q)));
    for s in order {
        let row = &shared[s * (n + 1)..(s + 1) * (n + 1)];
        let total: u32 = row.iter().sum();
        let Some(big) = (0..n).max_by_key(|&k| (row[k], std::cmp::Reverse(k))) else { continue };
        let enclosed = total > 0 && row[big] as f64 >= VASSAL_BORDER * total as f64;
        let weak = list[s].people <= VASSAL_PEOPLE * list[big].people;
        let akin = family(&list[s]).is_some() && family(&list[s]) == family(&list[big]);
        if enclosed && weak && akin && list[big].overlord.is_none() {
            list[s].overlord = Some(big as u16);
        }
    }
}
