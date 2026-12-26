//! Cultures: hearths, families, and how far each spreads.

use rg_geo::DetMath;
use crate::edits::{open_start, paint_locks, Edits};
use crate::flood::{flood, Rules, Sail, FAR, FREE};
use crate::ground::{Cell, Country, Ground, Step};
use crate::relax::{absorb, relax, Landmasses};
use crate::{Culture, CultureId, Kinship, Parent, RealmParams, WayOfLife, NOBODY};

/// Habitability-weighted land per culture, km². An Earth-like planet gets about 25. Our choice.
const LAND_PER_CULTURE: f64 = 2.3e6;
/// Hearths this far apart no longer get in each other's way, travel hours.
const HEARTH_SPACING_H: f64 = 420.0;
/// Parting times: closer hearths than this are dialects, sisters, cousins; beyond, strangers.
const KIN_H: [(f64, Kinship); 3] = [(480.0, Kinship::Dialect), (800.0, Kinship::Sister), (1300.0, Kinship::Cousin)];
/// A cell with fewer people per km² than this is wilderness (after smoothing).
const EMPTY_PER_KM2: f64 = 0.03;

/// Travel cost factor by way of life and country, in the order of [`Country`]:
/// jungle, grass, desert, temperate, taiga, tundra, ice. Our choice.
fn footing(way: WayOfLife) -> [f64; Country::COUNT] {
    match way {
        WayOfLife::Farmers => [2.0, 1.3, 4.0, 1.0, 2.0, 5.0, 15.0],
        WayOfLife::RiverPeople => [1.6, 1.3, 3.0, 1.0, 2.0, 5.0, 15.0],
        WayOfLife::Seafarers => [1.8, 1.5, 4.0, 1.1, 1.8, 4.0, 15.0],
        WayOfLife::Highlanders => [2.0, 1.3, 2.5, 1.0, 1.5, 2.5, 10.0],
        WayOfLife::Nomads => [4.0, 0.7, 1.0, 1.5, 2.0, 1.8, 10.0],
        WayOfLife::Woodlanders => [1.0, 1.6, 5.0, 1.2, 0.9, 1.6, 10.0],
    }
}

fn sail(way: WayOfLife) -> Sail {
    match way {
        WayOfLife::Seafarers => Sail { embark_h: 10.0, h_per_km: 1.0 / 8.0, hop_km: 1200.0 },
        _ => Sail { embark_h: 40.0, h_per_km: 1.0 / 4.0, hop_km: 200.0 },
    }
}

/// The cultures, and the culture index of every cell.
pub fn cultures(ground: &Ground, params: &RealmParams, edits: &Edits) -> (Vec<Culture>, Vec<u16>) {
    let (mut list, moved) = found(ground, params, edits);
    let index = |id: CultureId| {
        let id = moved.iter().find(|m| m.0 == id).map_or(id, |m| m.1);
        list.iter().position(|c| c.id == id).expect("painted cultures are founded") as u16
    };
    let locks = paint_locks(ground, &edits.culture_paint, index);

    // One stroke over the place it comes from must not wipe out a whole culture (as with seats).
    let sources: Vec<(usize, u16)> = list.iter().enumerate().map(|(k, c)| (open_start(ground, &locks, k as u16, ground.grid.nearest_node(c.hearth)), k as u16)).collect();
    let home: Vec<Country> = sources.iter().map(|&(a, _)| ground.cells[a].country).collect();
    let footings: Vec<_> = list.iter().map(|c| footing(c.way)).collect();
    let walk = |o: u16, a: usize, b: usize, step: &Step| {
        let (o, p, q) = (o as usize, &ground.cells[a], &ground.cells[b]);
        let ground_factor = 0.5 * (footings[o][p.country as usize] + footings[o][q.country as usize]);
        let foreign = if q.country == home[o] { 1.0 } else { 1.4 };
        let high = if q.height_m > 1500.0 && list[o].way != WayOfLife::Highlanders { 1.7 } else { 1.0 };
        // Rivers join people more than they part them, above all river people.
        let barrier = step.cross_h as f64 * if list[o].way == WayOfLife::RiverPeople { 0.1 } else { 0.5 };
        let along = if p.river > 0.0 && q.river > 0.0 { 0.75 } else { 1.0 };
        (step.walk_h as f64 * ground_factor * foreign * high * along * 0.5 * (p.wander + q.wander) + barrier) / list[o].expansion
    };
    let sail_of = |o: u16| sail(list[o as usize].way);
    let may_enter = |o: u16, a: usize| locks[a] == FREE || locks[a] == o;
    let rules = Rules { walk: &walk, sail: &sail_of, limit_h: f64::MAX, may_enter: Some(&may_enter) };
    let mut owner = if params.generated { flood(ground, &sources, &rules).owner } else { vec![NOBODY; ground.grid.n] };
    if params.generated {
        // Islands beyond everybody's reach were still settled by someone: the nearest people.
        let settled: Vec<(usize, u16)> = (0..ground.grid.n).filter(|&a| owner[a] != NOBODY && ground.cells[a].is_land).map(|a| (a, owner[a])).collect();
        let far = |_| Sail { embark_h: 40.0, h_per_km: 0.25, hop_km: f64::MAX };
        owner = flood(ground, &settled, &Rules { sail: &far, ..rules }).owner;
    }

    // Wilderness, judged over a wider area so that it doesn't come out as specks.
    let people = ground.smooth(|c| c.people, 4);
    let land = ground.smooth(|c| c.land_km2, 4);
    for (a, o) in owner.iter_mut().enumerate() {
        if !ground.cells[a].is_land || people[a] < EMPTY_PER_KM2 * land[a] {
            *o = NOBODY;
        }
        if locks[a] != FREE {
            *o = if ground.cells[a].is_land { locks[a] } else { NOBODY };
        }
    }
    let fixed: Vec<bool> = locks.iter().map(|&l| l != FREE).collect();
    if params.generated {
        let lands = Landmasses::new(ground);
        relax(ground, &mut owner, &fixed, 12, None);
        absorb(ground, &mut owner, None, |p| p.cells.len() >= 25 || p.cells.iter().any(|&a| fixed[a as usize]) || p.owner != NOBODY && lands.is_whole(p));
    }

    for (a, &o) in owner.iter().enumerate() {
        if o != NOBODY {
            list[o as usize].land_km2 += ground.cells[a].land_km2;
            list[o as usize].people += ground.cells[a].people;
        }
    }
    (list, owner)
}

/// How far a hearth may have shifted (other terrain or settings) and still be the culture that
/// was painted, km.
const SAME_HEARTH_KM: f64 = 300.0;

/// Choose the hearths and work out who descends from whom. Also returns which culture a painted
/// one is now, where its hearth has shifted.
fn found(ground: &Ground, params: &RealmParams, edits: &Edits) -> (Vec<Culture>, Vec<(CultureId, CultureId)>) {
    let grid = ground.grid;
    let good_land = |c: &Cell| c.land_km2 * c.habitability;
    let count = params.cultures.unwrap_or_else(|| (ground.cells.iter().map(good_land).sum::<f64>() / LAND_PER_CULTURE).round().max(1.0) as u32);
    let count = if params.generated { count as usize } else { 0 };
    let district = ground.smooth(good_land, 10);
    let mut score: Vec<f64> = (0..grid.n).map(|a| if ground.cells[a].is_land { district[a] * (0.35 * ground.luck(grid.dir[a], 2)).exp_det() } else { 0.0 }).collect();

    // Hearths wanted by an edit but not chosen by the generator come last, in order of id.
    let mut painted: Vec<u32> = edits.culture_paint.iter().filter_map(|p| p.to.owner()).map(|id| id.0).collect();
    painted.sort_unstable();
    painted.dedup();

    let mut out: Vec<Culture> = Vec::new();
    let mut moved: Vec<(CultureId, CultureId)> = Vec::new();
    let mut family_size: Vec<usize> = Vec::new();
    // Travel hours from each hearth so far, to later hearths.
    let mut reached: Vec<Vec<u32>> = Vec::new();
    loop {
        let best = (0..grid.n).max_by(|&a, &b| score[a].total_cmp(&score[b]).then(b.cmp(&a))).unwrap();
        let cell = if out.len() < count && score[best] > 0.0 {
            best
        } else {
            let known = |id: &u32| out.iter().any(|c| c.id.0 == *id) || moved.iter().any(|m| m.0.0 == *id);
            let Some(&id) = painted.iter().find(|id| !known(id)) else { break };
            let cell = grid.sample_node[id as usize] as usize;
            let km = |c: &Culture| c.hearth.angle_between(grid.dir[cell]) * ground.radius_km;
            let free = |c: &&Culture| !painted.contains(&c.id.0) && !moved.iter().any(|m| m.1 == c.id) && km(c) <= SAME_HEARTH_KM;
            if let Some(c) = out.iter().filter(free).min_by(|p, q| km(p).total_cmp(&km(q))) {
                moved.push((CultureId(id), c.id));
                continue;
            }
            cell
        };
        let id = CultureId(grid.node_sample[cell]);
        let hearth = grid.dir[cell];
        let hours = |k: usize| if reached[k][cell] == FAR { f64::MAX } else { reached[k][cell] as f64 / 3600.0 };

        // Descends from the nearest earlier culture, unless luck or a full family forbids it.
        let largest_family = (count / 4).max(4);
        let nearest = (0..out.len()).min_by(|&p, &q| hours(p).total_cmp(&hours(q)).then(p.cmp(&q)));
        let parent = nearest.and_then(|k| {
            let kinship = KIN_H.iter().find(|kin| hours(k) < kin.0)?.1;
            let family = out[k].family as usize;
            let related = family_size[family] < largest_family && ground.luck(hearth, 3) > -0.8;
            related.then_some(Parent { culture: k as u16, kinship })
        });
        let family = parent.map_or(out.len(), |p| out[p.culture as usize].family as usize);
        family_size.push(0);
        family_size[family] += 1;

        // Travel on foot and by boat, the same for everybody.
        let walk = |_: u16, a: usize, b: usize, step: &Step| {
            let f = footing(WayOfLife::Farmers);
            step.walk_h as f64 * 0.5 * (f[ground.cells[a].country as usize] + f[ground.cells[b].country as usize])
        };
        let boat = |_| Sail { embark_h: 20.0, h_per_km: 1.0 / 6.0, hop_km: 800.0 };
        let way_out = flood(ground, &[(cell, 0)], &Rules { walk: &walk, sail: &boat, limit_h: 3.0 * HEARTH_SPACING_H, may_enter: None }).time;
        for (s, &t) in score.iter_mut().zip(&way_out) {
            if t != FAR {
                let near = t as f64 / 3600.0 / HEARTH_SPACING_H;
                *s *= 1.0 - (-near * near).exp_det();
            }
        }
        reached.push(way_out);

        out.push(Culture {
            id,
            hearth,
            way: way_of_life(ground, cell),
            expansion: (0.3 * ground.luck(hearth, 4)).exp_det(),
            parent,
            family: family as u16,
            land_km2: 0.0,
            people: 0.0,
        });
    }
    (out, moved)
}

/// What the land around a hearth makes of its people.
fn way_of_life(ground: &Ground, hearth: usize) -> WayOfLife {
    let grid = ground.grid;
    // The district: everything within six cells.
    let mut cells = vec![hearth];
    let mut seen = std::collections::BTreeSet::from([hearth]);
    let mut from = 0;
    for _ in 0..6 {
        let to = cells.len();
        for k in from..to {
            for &b in grid.neighbors(cells[k]) {
                if seen.insert(b as usize) {
                    cells.push(b as usize);
                }
            }
        }
        from = to;
    }
    let all = cells.len() as f64;
    let land: Vec<&Cell> = cells.iter().map(|&a| &ground.cells[a]).filter(|c| c.is_land).collect();
    let share = |f: &dyn Fn(&Cell) -> bool| land.iter().filter(|c| f(c)).count() as f64 / land.len().max(1) as f64;
    if share(&|c| matches!(c.country, Country::Grass | Country::Desert)) > 0.6 && share(&|c| c.river > 0.0) < 0.12 {
        WayOfLife::Nomads
    } else if share(&|c| c.height_m > 1200.0) > 0.5 {
        WayOfLife::Highlanders
    } else if 1.0 - land.len() as f64 / all > 0.4 {
        WayOfLife::Seafarers
    } else if share(&|c| c.river > 0.3) > 0.15 {
        WayOfLife::RiverPeople
    } else if share(&|c| matches!(c.country, Country::Jungle | Country::Taiga)) > 0.6 {
        WayOfLife::Woodlanders
    } else {
        WayOfLife::Farmers
    }
}
