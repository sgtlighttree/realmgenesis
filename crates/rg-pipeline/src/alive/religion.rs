//! Religions: the old beliefs of each family of cultures, and those that were founded somewhere
//! and spread along the roads and sea routes (`docs/design/alive-world-roads-and-provinces.md` §8).
//! All invented, and all numbers are our own choice.

use super::rg_realms::{NOBODY, Realms, To, WayOfLife};
use super::rg_routes::Routes;
use super::rg_routes::travel::{HARBOUR_DAYS, QUAY_DAYS, WALK_H_PER_DAY};
use super::rg_settle::{SettlementId, Society, TechLevel};
use glam::DVec3;
use rg_geo::CubeField;
use super::rg_realms::{painted, Kinship, Paint, Town};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::fbm;
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

/// Names a religion for good. One that was founded: the town (`SettlementId`) where that was. The
/// old beliefs of a family of cultures: the hearth of its first culture, with [`OLD`] added.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct ReligionId(pub u32);

const OLD: u32 = 1 << 20;

impl ReligionId {
    pub fn old(hearth: u32) -> Self {
        ReligionId(hearth | OLD)
    }

    /// The town where it was founded; `None` for old beliefs.
    pub fn city(self) -> Option<u32> {
        (self.0 & OLD == 0).then_some(self.0)
    }

    /// For old beliefs: the `CultureId` they have their name from.
    pub fn people(self) -> Option<u32> {
        (self.0 & OLD != 0).then_some(self.0 & !OLD)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Belief {
    OneGod,
    ManyGods,
    /// Two powers that fight over the world.
    TwoPowers,
    /// A way to live, taught by its founder, rather than gods.
    Teaching,
    Spirits,
    Ancestors,
}

impl Belief {
    pub const ALL: [Belief; 6] = [Belief::OneGod, Belief::ManyGods, Belief::TwoPowers, Belief::Teaching, Belief::Spirits, Belief::Ancestors];

    pub fn words(self) -> &'static str {
        match self {
            Belief::OneGod => "One god",
            Belief::ManyGods => "Many gods",
            Belief::TwoPowers => "Two powers that fight over the world",
            Belief::Teaching => "A teaching without gods",
            Belief::Spirits => "Spirits in all things",
            Belief::Ancestors => "The ancestors watch over the living",
        }
    }
}

/// What is most sacred to people who live like this.
pub fn sacred(way: WayOfLife) -> &'static str {
    match way {
        WayOfLife::Farmers => "the earth and the harvest",
        WayOfLife::RiverPeople => "the rivers and their floods",
        WayOfLife::Seafarers => "the sea and its storms",
        WayOfLife::Highlanders => "the high peaks",
        WayOfLife::Nomads => "the open sky",
        WayOfLife::Woodlanders => "the old trees",
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Religion {
    pub id: ReligionId,
    /// Where it comes from.
    pub at: DVec3,
    /// The `CultureId` it began in, whose way of life says what is sacred.
    pub culture: u32,
    /// The religion it split from (index in the same list, always a lower one).
    pub parent: Option<u16>,
    pub belief: Belief,
    /// Founded or split off by hand.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub by_hand: bool,
    /// Where most people follow it.
    pub land_km2: f64,
    pub people: f64,
}

impl Religion {
    /// As on a map: "Faith of Orrun". A name that somebody typed with the word in it stays.
    pub fn title(&self, name: &str) -> String {
        let said = ["faith", "church", "way", "ways", "path", "cult", "temple", "gods", "teachings", "teaching", "beliefs", "religion", "order"];
        if name.is_empty() || name.split_whitespace().any(|w| said.contains(&w.to_lowercase().as_str())) || name.to_lowercase().ends_with("ism") {
            return name.to_string();
        }
        match self.belief {
            _ if self.id.city().is_none() => format!("Old Ways of the {name}"),
            Belief::ManyGods => format!("Gods of {name}"),
            Belief::TwoPowers => format!("Path of {name}"),
            Belief::Teaching => format!("Teachings of {name}"),
            _ => format!("Faith of {name}"),
        }
    }
}

pub(super) struct Input<'a> {
    pub seed: u64,
    pub radius_km: f64,
    pub society: &'a Society,
    /// The towns with what the generator had before the edits.
    pub towns: &'a [Town],
    pub realms: &'a Realms,
    pub routes: &'a Routes,
    pub tech: TechLevel,
    pub edits: &'a Edits,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub(super) struct Edits {
    /// Towns in which a religion begins, or none does, because the user says so.
    pub founded: Vec<u32>,
    pub ended: Vec<u32>,
    pub paint: Vec<Paint<ReligionId>>,
}

/// How many are founded: so many, and one more for each so many people; never more than `MOST`.
const FIRST: f64 = 2.0;
const PER_PEOPLE: f64 = 100.0e6;
const MOST: usize = 8;
/// Founding cities this far apart don't get in each other's way, km.
const APART_KM: f64 = 3000.0;
/// Days of travel that a missionary's way counts for: among the own people, related ones, strangers.
const AMONG: [f64; 3] = [1.0, 1.5, 2.5];
/// Extra days for each state border.
const BORDER_DAYS: f64 = 5.0;
/// How far a religion gets by about 1300 CE, days: from the unluckiest to the luckiest. By then
/// most people on Earth followed one that had been founded somewhere.
const REACH_DAYS: [f64; 2] = [90.0, 320.0];
/// One founded by hand is a lucky one.
const REACH_BY_HAND: f64 = 180.0;
/// The largest splits when at least this share of it follows from another culture.
const SPLIT: f64 = 0.15;
/// Country people follow the town this near, km (thrice as far to go across a culture's border).
const COUNTRY_KM: f64 = 220.0;

/// The religions, and the one most people follow in every cell of the society grid.
pub(super) fn religions(input: &Input) -> (Vec<Religion>, CubeField<u16>) {
    let grid = super::society_grid();
    let r = input.realms;
    let towns = &input.society.settlements;
    let salt = (input.seed ^ (input.seed >> 32)) as u32 ^ 0xFA17_4000;
    // Luck tied to a place, about -1..1, so that what happens elsewhere doesn't change it.
    let luck = |d: DVec3, stream: u32| (fbm(d, salt ^ stream, 40.0, 1, 0.5) / 0.35).clamp(-1.0, 1.0);

    let mut list: Vec<Religion> = Vec::new();
    let mut old_of: Vec<u16> = Vec::new();
    for c in &r.cultures {
        let shared = c.parent.filter(|p| p.kinship != Kinship::Cousin || luck(c.hearth, 1) > 0.0);
        old_of.push(shared.map_or(list.len() as u16, |p| old_of[p.culture as usize]));
        if shared.is_none() {
            let belief = [Belief::Spirits, Belief::Ancestors, Belief::ManyGods][((luck(c.hearth, 2) + 1.0) * 1.49) as usize];
            let parent = c.parent.map(|p| old_of[p.culture as usize]);
            list.push(Religion { id: ReligionId::old(c.id.0), at: c.hearth, culture: c.id.0, parent, belief, by_hand: false, land_km2: 0.0, people: 0.0 });
        }
    }

    let cities = founding_cities(input, &luck);
    let first = list.len();
    let mut reach = Vec::new();
    for &City { town, by_hand, luck_at } in &cities {
        let t = &towns[town];
        let Some(c) = super::culture_of(r, t.id.index(), t.dir) else { continue };
        let belief = [Belief::OneGod, Belief::ManyGods, Belief::Teaching, Belief::TwoPowers][((luck(luck_at, 3) + 1.0) * 1.99) as usize];
        list.push(Religion { id: ReligionId(t.id.0), at: t.dir, culture: c.id.0, parent: None, belief, by_hand, land_km2: 0.0, people: 0.0 });
        let days = REACH_DAYS[0] + (REACH_DAYS[1] - REACH_DAYS[0]) * 0.5 * (1.0 + luck(luck_at, 4));
        // The older the world, the longer they have been on their way.
        let since = match input.tech {
            TechLevel::EarlyFarming => 0.2,
            TechLevel::Classical => 0.5,
            TechLevel::Medieval => 1.0,
            TechLevel::EarlyModern => 1.3,
            TechLevel::EarlyIndustrial => 1.6,
        };
        reach.push(since * if by_hand { days.max(REACH_BY_HAND) } else { days });
    }
    let mut follows: Vec<Option<u16>> = spread(input, &list, first, &reach);
    split(input, &mut list, first, &mut follows);

    // The country follows its towns, as far as they are near.
    let nearest = nearest_towns(input, &grid);
    let mut owner: Vec<u16> = (0..grid.n).map(|a| {
        let sample = grid.node_sample[a] as usize;
        let Some(&old) = old_of.get(r.culture.data[sample] as usize) else { return NOBODY };
        nearest[a].and_then(|t| follows[t]).unwrap_or(old)
    }).collect();
    // A town alone on its island, where no people has spread on the map, still belongs to the nearest one.
    for (t, town) in towns.iter().enumerate() {
        let (a, c) = (grid.sample_node[town.id.index()] as usize, super::culture_of(r, town.id.index(), town.dir));
        if let (NOBODY, Some(c)) = (owner[a], c) {
            let old = r.cultures.iter().position(|k| k.id == c.id).map_or(NOBODY, |k| old_of[k]);
            owner[a] = follows[t].unwrap_or(old);
        }
    }
    // A people whose old beliefs are those of a related one: these.
    let index = |id: ReligionId| match id.people() {
        Some(c) => r.cultures.iter().position(|k| k.id.0 == c).map(|k| old_of[k]),
        None => list.iter().position(|r| r.id == id).map(|k| k as u16),
    };
    let paint: Vec<Paint<ReligionId>> = input.edits.paint.iter().filter(|p| p.to.owner().is_none_or(|id| index(id).is_some())).cloned().collect();
    for (a, to) in painted(&grid.dir, &paint).into_iter().enumerate() {
        owner[a] = match to {
            Some(To::Owner(id)) => index(id).expect("filtered"),
            Some(To::Nobody) => old_of.get(r.culture.data[grid.node_sample[a] as usize] as usize).copied().unwrap_or(NOBODY),
            Some(To::Generated) | None => owner[a],
        };
    }
    let people = input.society.people_per_cell();
    for (a, &o) in owner.iter().enumerate() {
        if let Some(r) = list.get_mut(o as usize) {
            let sample = grid.node_sample[a] as usize;
            r.people += people.data[sample] as f64;
            r.land_km2 += input.society.land_km2.data[sample] as f64;
        }
    }
    (list, CubeField { res: grid.res, data: grid.sample_node.iter().map(|&a| owner[a as usize]).collect() })
}

/// A founding city: position in the list of towns, whether by hand, and the place that its luck is
/// tied to.
struct City {
    town: usize,
    by_hand: bool,
    luck_at: DVec3,
}

/// The generator's town that the town `id` stands for: its id and how large it was. `None` when
/// the user made it.
fn origin(input: &Input, id: u32) -> Option<(u32, u32)> {
    let t = input.towns.iter().find(|t| t.id == id && !t.gone)?;
    match t.instead_of {
        Some(old) => input.towns.iter().find(|g| g.id == old && g.generated.is_some()),
        None => Some(t),
    }
    .and_then(|g| Some((g.id, g.generated?)))
}

/// The town that stands for this one of the generator's: itself or where the user moved it.
/// `None` when it was taken away.
fn stands_now(input: &Input, made: &Town) -> Option<u32> {
    let moved = input.towns.iter().find(|t| t.instead_of == Some(made.id));
    moved.map(|t| t.id).or((!made.gone).then_some(made.id))
}

/// Luck and distances go by the cell of a town, not by its exact place, which an edit or a finer
/// world can shift.
fn place(id: u32) -> DVec3 {
    SettlementId(id).cell_centre()
}

/// Large towns far from each other, with luck. As with states, the choice is made among the towns
/// as the generator had them. So an edited town doesn't change what people believe elsewhere, and
/// a moved one takes its religion along.
fn founding_cities(input: &Input, luck: &dyn Fn(DVec3, u32) -> f64) -> Vec<City> {
    let towns = &input.society.settlements;
    let made: Vec<(&Town, f64)> = input.towns.iter().filter_map(|t| Some((t, t.generated? as f64))).collect();
    let in_towns: f64 = towns.iter().map(|t| t.population as f64).sum();
    let everybody = input.society.total_population - in_towns + made.iter().map(|t| t.1).sum::<f64>();
    let wanted = if input.tech == TechLevel::EarlyFarming { 0 } else { ((FIRST + everybody / PER_PEOPLE) as usize).min(MOST) };
    let mut score: Vec<f64> = made.iter().map(|(t, people)| people.sqrt() * (1.0 + 0.8 * luck(place(t.id), 5))).collect();
    let position = |id: u32| towns.iter().position(|t| t.id.0 == id);
    let mut out: Vec<City> = Vec::new();
    for _ in 0..wanted {
        let best = (0..made.len()).max_by(|&a, &b| score[a].total_cmp(&score[b]).then(made[b].0.id.cmp(&made[a].0.id)));
        let Some(best) = best.filter(|&b| score[b] > 0.0) else { break };
        let chosen = made[best].0;
        // One that the user has ended or taken away keeps its place in the choice, so that no
        // other takes it.
        if let Some(town) = stands_now(input, chosen).filter(|id| !input.edits.ended.contains(id)).and_then(position) {
            out.push(City { town, by_hand: false, luck_at: place(chosen.id) });
        }
        for (s, (t, _)) in score.iter_mut().zip(&made) {
            let near = place(t.id).distance(place(chosen.id)) * input.radius_km / APART_KM;
            *s *= (near * near).min(1.0);
        }
    }
    for &id in &input.edits.founded {
        let Some(town) = position(id) else { continue };
        match out.iter_mut().find(|o| o.town == town) {
            Some(o) => o.by_hand = true,
            None => out.push(City { town, by_hand: true, luck_at: place(origin(input, id).map_or(id, |o| o.0)) }),
        }
    }
    out
}

/// From town to town along the roads and routes. Each town follows the one that reaches it first.
fn spread(input: &Input, list: &[Religion], first: usize, reach: &[f64]) -> Vec<Option<u16>> {
    let (r, routes) = (input.realms, input.routes);
    let index = |id: u32| r.cultures.iter().position(|c| c.id.0 == id).unwrap_or(0);
    let mut around: Vec<Vec<(usize, f64)>> = vec![Vec::new(); routes.knots.len()];
    let mut join = |ends: [u32; 2], out: f64, home: f64| {
        around[ends[0] as usize].push((ends[1] as usize, out));
        around[ends[1] as usize].push((ends[0] as usize, home));
    };
    routes.roads.iter().for_each(|w| join(w.ends, w.walk_h / WALK_H_PER_DAY, w.walk_h / WALK_H_PER_DAY));
    for s in &routes.sea {
        let wait = if s.river { QUAY_DAYS } else { HARBOUR_DAYS };
        join(s.ends, wait + s.out_days, wait + s.home_days);
    }
    let at: Vec<(u16, u16)> = routes.knots.iter().map(|k| (r.culture.nearest(k.at), r.state.nearest(k.at))).collect();
    let mut found: Vec<Option<u16>> = vec![None; routes.knots.len()];
    // Seconds, so that the order is the same on every machine.
    let mut heap = BinaryHeap::new();
    for (k, f) in list.iter().enumerate().skip(first) {
        if let Some(n) = routes.knots.iter().position(|n| n.town == f.id.city()) {
            heap.push(Reverse((0u64, k as u16, n)));
        }
    }
    let mut best: BTreeMap<usize, u64> = BTreeMap::new();
    while let Some(Reverse((t, who, a))) = heap.pop() {
        if found[a].is_some() {
            continue;
        }
        found[a] = Some(who);
        let home = index(list[who as usize].culture);
        for &(b, days) in around[a].iter().filter(|n| found[n.0].is_none()) {
            let there = at[b].0 as usize;
            let kin = r.cultures.get(there).is_some_and(|c| c.family == r.cultures[home].family);
            let among = if there == home { AMONG[0] } else if kin { AMONG[1] } else { AMONG[2] };
            let border = if at[a].1 != at[b].1 { BORDER_DAYS } else { 0.0 };
            let next = t + ((days * among + border) * 86_400.0) as u64 + 1;
            if next as f64 <= reach[who as usize - first] * 86_400.0 && best.get(&b).is_none_or(|&o| next < o) {
                best.insert(b, next);
                heap.push(Reverse((next, who, b)));
            }
        }
    }
    let of: BTreeMap<u32, u16> = routes.knots.iter().zip(&found).filter_map(|(k, f)| Some((k.town?, (*f)?))).collect();
    input.society.settlements.iter().map(|t| of.get(&t.id.0).copied()).collect()
}

/// The largest religion breaks apart: the largest foreign culture in it goes its own way.
fn split(input: &Input, list: &mut Vec<Religion>, first: usize, follows: &mut [Option<u16>]) {
    let (towns, r) = (&input.society.settlements, input.realms);
    let mut people: BTreeMap<u16, f64> = BTreeMap::new();
    let mut by_culture: BTreeMap<(u16, u16), f64> = BTreeMap::new();
    let culture: Vec<u16> = towns.iter().map(|t| r.culture.nearest(t.dir)).collect();
    let near = |d: DVec3| (0..towns.len()).min_by(|&a, &b| towns[a].dir.distance_squared(d).total_cmp(&towns[b].dir.distance_squared(d)));
    // Counted by the towns as the generator had them, one that was taken away with its neighbour:
    // or an edit to one town could make another religion the largest, and that one would split.
    for made in input.towns {
        let Some(size) = made.generated else { continue };
        let now = stands_now(input, made).and_then(|id| towns.iter().position(|t| t.id.0 == id));
        let Some(t) = now.or_else(|| near(place(made.id))) else { continue };
        let Some(f) = follows[t] else { continue };
        *people.entry(f).or_default() += size as f64;
        *by_culture.entry((f, now.map_or_else(|| r.culture.nearest(place(made.id)), |t| culture[t]))).or_default() += size as f64;
    }
    let Some((&who, &all)) = people.iter().max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0))) else { return };
    let home = list[who as usize].culture;
    let foreign = by_culture.iter().filter(|((f, c), _)| *f == who && r.cultures.get(*c as usize).is_some_and(|c| c.id.0 != home));
    let Some((&(_, c), &much)) = foreign.max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0))) else { return };
    let taken: BTreeSet<ReligionId> = list[first..].iter().map(|r| r.id).collect();
    let mine = |t: &usize| follows[*t] == Some(who) && culture[*t] == c;
    let city = (0..towns.len()).filter(mine).filter(|&t| !taken.contains(&ReligionId(towns[t].id.0)));
    // By the size the generator gave it, so that a town made larger doesn't take the religion over.
    let size = |t: usize| origin(input, towns[t].id.0).map_or(0, |o| o.1);
    let Some(city) = city.max_by_key(|&t| (size(t), Reverse(towns[t].id))) else { return };
    // If the user has ended it or taken its city away, no other town may begin the same one again.
    let was_here = |d: DVec3| r.culture.nearest(d) == c && near(d).is_some_and(|t| follows[t] == Some(who));
    let was_larger = |t: &&Town| t.generated.is_some_and(|n| n > size(city)) && stands_now(input, t).is_none() && was_here(place(t.id));
    if much < SPLIT * all || input.edits.ended.contains(&towns[city].id.0) || input.towns.iter().any(|t| was_larger(&t)) {
        return;
    }
    let new = list.len() as u16;
    let belief = list[who as usize].belief;
    list.push(Religion { id: ReligionId(towns[city].id.0), at: towns[city].dir, culture: r.cultures[c as usize].id.0, parent: Some(who), belief, by_hand: false, land_km2: 0.0, people: 0.0 });
    for t in 0..towns.len() {
        if follows[t] == Some(who) && culture[t] == c {
            follows[t] = Some(new);
        }
    }
}

/// The town each cell looks to, if one is near.
fn nearest_towns(input: &Input, grid: &Grid) -> Vec<Option<usize>> {
    let (r, towns) = (input.realms, &input.society.settlements);
    let sample = |a: usize| grid.node_sample[a] as usize;
    let mut found: Vec<Option<usize>> = vec![None; grid.n];
    let mut best = vec![u32::MAX; grid.n];
    let mut heap: BinaryHeap<_> = towns.iter().enumerate().map(|(t, s)| Reverse((0u32, t, grid.sample_node[s.id.index()] as usize))).collect();
    while let Some(Reverse((m, t, a))) = heap.pop() {
        if found[a].is_some() {
            continue;
        }
        found[a] = Some(t);
        for &b in grid.neighbors(a) {
            let b = b as usize;
            if found[b].is_some() || r.culture.data[sample(b)] == NOBODY {
                continue;
            }
            let foreign = r.culture.data[sample(a)] != r.culture.data[sample(b)] || r.state.data[sample(a)] != r.state.data[sample(b)];
            let km = grid.dir[a].distance(grid.dir[b]) * input.radius_km * if foreign { 3.0 } else { 1.0 };
            let next = m + (km * 1000.0) as u32;
            if next as f64 <= COUNTRY_KM * 1000.0 && next < best[b] {
                best[b] = next;
                heap.push(Reverse((next, t, b)));
            }
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use rg_geo::DetMath;
    use crate::World;
    use crate::alive::rg_realms::Shape;
    use crate::alive::{AliveEdits, AliveParams, BorderEdit, HandBorder, rename, rg_names::Kind, settle_again, tests::peopled_world, typed};

    fn settled(w: &World, edits: &AliveEdits) -> World {
        let mut out = w.clone();
        out.params.alive.edits = edits.clone();
        out.alive = settle_again(w, &out.params.alive, &|_| true);
        out
    }

    #[test]
    fn religions_begin_and_spread() {
        let w = peopled_world();
        let a = w.alive.clone().unwrap();
        let at = |a: &crate::alive::Alive, id: u32| a.society.settlements.iter().find(|t| t.id.0 == id).unwrap().id.cell_centre();
        let founded: Vec<u32> = a.religions.iter().filter_map(|r| r.id.city()).collect();
        assert!(founded.len() >= 2 && a.religions.len() > founded.len());
        for (k, r) in a.religions.iter().enumerate() {
            assert!(r.parent.is_none_or(|p| (p as usize) < k) && a.realms.cultures.iter().any(|c| c.id.0 == r.culture));
            let title = a.religion_title(r);
            match r.id.city() {
                Some(city) => {
                    assert_eq!(a.religion_at(at(&a, city)), Some(r), "it is followed where it began");
                    assert!(r.people > 0.0 && !title.starts_with("Old"));
                }
                None => assert!(title.starts_with("Old Ways of the "), "{title}"),
            }
        }
        // Wherever a culture lives, people believe something, and so do towns alone on an island.
        let grid = crate::alive::society_grid();
        let towns: BTreeSet<u32> = a.society.settlements.iter().map(|t| grid.sample_node[t.id.index()]).collect();
        for (k, &c) in a.realms.culture.data.iter().enumerate() {
            assert_eq!(c == NOBODY && !towns.contains(&grid.sample_node[k]), a.religion.data[k] == NOBODY);
        }
        let all: f64 = a.religions.iter().map(|r| r.people).sum();
        let of_cities: f64 = a.religions.iter().filter(|r| r.id.city().is_some()).map(|r| r.people).sum();
        println!("{:.0}% follow one that was founded", 100.0 * of_cities / all);
        assert!((all / a.society.total_population - 1.0).abs() < 0.05 && of_cities > 0.3 * all && of_cities < 0.95 * all);

        // By hand: one ends, another begins and gets a name, and some land is painted.
        let city = a.society.settlements.iter().filter(|t| !founded.contains(&t.id.0)).max_by_key(|t| t.population).unwrap().id.0;
        let mut e = w.params.alive.edits.clone();
        e.set_religion(&w, founded[0], false);
        e.set_religion(&w, city, true);
        let mut now = settled(&w, &e);
        rename(&mut now, Kind::Religion, city, typed("the Quiet Order").unwrap());
        let b = now.alive.clone().unwrap();
        let there = |a: &crate::alive::Alive, id: u32| a.religions.iter().find(|r| r.id == ReligionId(id)).cloned();
        assert!(there(&b, founded[0]).is_none());
        let new = there(&b, city).unwrap();
        assert!(new.by_hand && new.people > 0.0 && b.religion_title(&new) == "the Quiet Order");
        // Which people live where, and who rules them, is as before.
        assert!(b.realms == a.realms && b.trade == a.trade);
        // The short way, which spreads only the religions, gives what the long way gives.
        assert!(super::super::only_religions_differ(&w, &AliveParams { edits: e.clone(), ..w.params.alive.clone() }));
        assert!(!super::super::only_religions_differ(&w, &w.params.alive), "no change: all of it is made again");
        let mut long = w.clone();
        long.alive.as_mut().unwrap().behind = true;
        assert!(settled(&long, &e).alive == settled(&w, &e).alive);
        let mut e = now.params.alive.edits.clone();
        let far = b.society.settlements.iter().filter(|t| b.religion_at(t.id.cell_centre()).is_some_and(|r| r.id != new.id)).max_by_key(|t| t.population).unwrap().id.cell_centre();
        let dab = |to| HandBorder { seed: w.params.tectonics.seed, what: BorderEdit::Religion(to), area: Shape::Brush { path: vec![far], radius_rad: 0.03 } };
        e.borders.push(dab(To::Owner(new.id)));
        let painted = settled(&now, &e);
        assert_eq!(painted.alive.as_ref().unwrap().religion_at(far).unwrap().id, new.id);
        // The way back: the old ways, then as it would be.
        e.borders.push(dab(To::Nobody));
        assert!(settled(&now, &e).alive.unwrap().religion_at(far).unwrap().id.city().is_none());
        e.borders.push(dab(To::Generated));
        assert_eq!(settled(&now, &e).alive.unwrap().religion_at(far).unwrap().id, b.religion_at(far).unwrap().id);

        let back = crate::file::from_file(&crate::file::to_file(&painted)).unwrap();
        assert!(back.alive == painted.alive && back.params.alive == painted.params.alive);
        // Early farmers have only their old beliefs.
        let mut early = w.params.alive.clone();
        early.settle.tech = TechLevel::EarlyFarming;
        assert!(settle_again(&w, &early, &|_| true).unwrap().religions.iter().all(|r| r.id.city().is_none()));
    }

    /// Ending, moving or resizing one town changes the religion that began there and no other.
    #[test]
    fn religions_stay_with_their_town() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let founded = |w: &World| -> Vec<(u32, Belief)> { w.alive.as_ref().unwrap().religions.iter().filter_map(|r| Some((r.id.city()?, r.belief))).collect() };
        let before = founded(&w);
        let split = a.religions.iter().filter(|r| r.parent.is_some()).find_map(|r| r.id.city());
        for id in split.into_iter().chain([before[0].0]) {
            let mut e = w.params.alive.edits.clone();
            e.set_religion(&w, id, false);
            let now = founded(&settled(&w, &e));
            // One that split off can come from another once that one is gone, but not the same again.
            let had_split = a.religions.iter().any(|r| r.parent.is_some_and(|p| a.religions[p as usize].id.city() == Some(id)));
            assert!(!now.iter().any(|n| n.0 == id));
            if !had_split && a.religions.iter().any(|r| r.id.city() == Some(id) && r.parent.is_some()) {
                assert_eq!(now.len(), before.len() - 1, "the one that split off is not founded again");
            }
        }
        let first = a.religions.iter().find(|r| r.id.city().is_some() && r.parent.is_none()).unwrap();
        let id = first.id.city().unwrap();
        let mut e = w.params.alive.edits.clone();
        // A few hundred km away, where there is land.
        let (x, y) = first.at.any_orthonormal_pair();
        let new = (0..60).find_map(|i| {
            let turn = i as f64 * 0.7;
            let d = (first.at + (x * turn.cos_det() + y * turn.sin_det()) * (0.04 + 0.001 * i as f64)).normalize();
            e.move_town(&w, id, d).ok()
        });
        let new = new.expect("land");
        let moved = settled(&w, &e);
        let now = founded(&moved);
        assert!(now.contains(&(new, first.belief)) && !now.iter().any(|n| n.0 == id), "it came along: {now:?}");
        let old_name = a.name(Kind::Religion, id).unwrap();
        assert_eq!(moved.alive.as_ref().unwrap().name(Kind::Religion, new), Some(old_name));
        // Another town in its old place is another town, also when the first one was taken away.
        let mut e = moved.params.alive.edits.clone();
        assert_eq!(e.add_town(&moved, place(id)), Ok(id));
        assert_eq!(founded(&settled(&moved, &e)), now);
        let town_of = |w: &World, id: u32| *w.alive.as_ref().unwrap().society.settlements.iter().find(|t| t.id.0 == id).unwrap();
        let mut e = w.params.alive.edits.clone();
        e.remove_town(w.params.tectonics.seed, &town_of(&w, id));
        let gone = settled(&w, &e);
        let mut rest = founded(&gone);
        assert!(!rest.iter().any(|n| n.0 == id));
        assert_eq!(e.add_town(&gone, place(id)), Ok(id));
        let anew = settled(&gone, &e);
        assert!(!founded(&anew).iter().any(|n| n.0 == id));
        // The place of a town that was taken away is free for one that brings its religion.
        let (other, belief) = *rest.iter().find(|r| a.religions.iter().any(|o| o.id.city() == Some(r.0) && o.parent.is_none())).unwrap();
        e = gone.params.alive.edits.clone();
        assert_eq!(e.move_town(&gone, other, place(id)), Ok(id));
        rest.iter_mut().filter(|r| r.0 == other).for_each(|r| *r = (id, belief));
        let there = founded(&settled(&gone, &e));
        assert!(there.contains(&(id, belief)) && !there.iter().any(|n| n.0 == other));
        // A town shifted inside its cell (as one that was kept on a finer world) believes as before.
        let mut e = w.params.alive.edits.clone();
        let shift = (first.at + first.at.any_orthonormal_vector() * 0.001).normalize();
        e.move_town(&w, id, shift).unwrap();
        assert_eq!(founded(&settled(&w, &e)), before);
        // When the town of a religion that split off is taken away, no other takes it over.
        if let Some(s) = split {
            let mut e = w.params.alive.edits.clone();
            e.remove_town(w.params.tectonics.seed, &town_of(&w, s));
            assert_eq!(founded(&settled(&w, &e)).len(), before.len() - 1);
        }
        // With a moved town in it, the short way still gives what the long way gives.
        let other = before.iter().find(|b| b.0 != id).unwrap().0;
        let mut e = moved.params.alive.edits.clone();
        e.set_religion(&moved, other, false);
        let mut long = moved.clone();
        long.alive.as_mut().unwrap().behind = true;
        assert!(settled(&long, &e).alive == settled(&moved, &e).alive);
    }

    /// Paint for the old beliefs of a people finds them when their hearth has shifted a cell.
    #[test]
    fn paint_of_old_beliefs_follows_the_hearth() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let old = a.religions.iter().find(|r| r.id.people().is_some()).unwrap();
        let hearth = old.id.people().unwrap();
        let beside = (0..).map(|i| hearth + 1 + i).find(|&c| crate::alive::SettlementId::is_cell(c as u64) && a.realms.cultures.iter().all(|k| k.id.0 != c)).unwrap();
        let city = a.religions.iter().find_map(|r| r.id.city()).unwrap();
        let far = crate::alive::SettlementId(city).cell_centre();
        let mut e = w.params.alive.edits.clone();
        let paint = |id| HandBorder { seed: w.params.tectonics.seed, what: BorderEdit::Religion(To::Owner(id)), area: Shape::Brush { path: vec![far], radius_rad: 0.03 } };
        e.borders.push(paint(ReligionId::old(beside)));
        assert_eq!(e.waiting(&w).borders, 0);
        let now = settled(&w, &e);
        assert_eq!(now.alive.unwrap().religion_at(far).unwrap().id, old.id);
    }
}
