//! Soldiers: how many a state has, where they lie, and which armies are in the field
//! (docs/design/alive-world-powers.md §3).
//!
//! Distances are between grid cells, not between the towns as they stand: on a finer world those
//! have moved a little, and the armies should be the same.

use super::relations::Stance;
use super::{Alive, Kind};
use glam::DVec3;
use rg_realms::{BorderKind, NOBODY, ProvinceKind, StateId, WayOfLife};
use rg_settle::{Settlement, SettlementId, TechLevel};
use serde::{Deserialize, Serialize};

/// A border this close makes a town a border town.
const BORDER_KM: f64 = 60.0;
/// Garrisons a state lists: this many, and one more for each so many people.
const GARRISONS: usize = 12;
const PEOPLE_PER_GARRISON: f64 = 5.0e6;
/// No army is larger: for sums that fit, whatever a file says.
pub const MOST: u32 = 100_000_000;
/// Smaller ones aren't listed.
const SMALLEST: f64 = 50.0;
/// The part of all soldiers in garrisons and small posts, in peace and at war.
const HELD: [f64; 2] = [0.6, 0.4];
/// What isn't in the garrisons listed: small posts.
const POSTS: f64 = 0.15;

/// Why soldiers lie in a town. The state is the one they watch.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum GarrisonReason {
    Seat,
    March,
    Border(StateId),
    /// A road to that state goes over a pass here, or over a river.
    Pass(StateId),
    Crossing(StateId),
    /// An enemy over the sea.
    Harbour(StateId),
    LargeTown,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Garrison {
    pub town: SettlementId,
    pub men: u32,
    pub reason: GarrisonReason,
}

/// Tells the armies of a state apart.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum ArmyOf {
    AtHome,
    Against(StateId),
    /// Raised by hand; the number is any.
    New(u32),
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum Place {
    Town(SettlementId),
    /// By hand: anywhere, also at sea.
    At(DVec3),
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Army {
    pub of: ArmyOf,
    pub place: Place,
    pub men: u32,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub by_hand: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StateArmy {
    pub state: StateId,
    /// The largest first.
    pub garrisons: Vec<Garrison>,
    /// In places too small to list.
    pub posts: u32,
    pub field: Vec<Army>,
}

impl StateArmy {
    pub fn soldiers(&self) -> u32 {
        self.garrisons.iter().map(|g| g.men).chain(self.field.iter().map(|a| a.men)).fold(self.posts, u32::saturating_add)
    }
}

/// What the user did to one army of a state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ByHand {
    pub state: StateId,
    pub of: ArmyOf,
    /// `None`: where it stands without the user.
    pub at: Option<DVec3>,
    /// `None`: as many as without the user. 0: the army is gone.
    pub men: Option<u32>,
}

/// Soldiers per 1000 people, in peace and at war. Sources: the design document, §3.1.
fn share(tech: TechLevel) -> [f64; 2] {
    match tech {
        TechLevel::EarlyFarming => [0.0, 5.0],
        TechLevel::Classical => [6.0, 10.0],
        TechLevel::Medieval => [1.0, 3.0],
        TechLevel::EarlyModern => [6.0, 18.0],
        TechLevel::EarlyIndustrial => [8.0, 25.0],
    }
}

/// Peoples who live on horseback field more.
const RIDERS: f64 = 2.0;

/// One for each state, sorted by its id. Needs the relations.
pub(super) fn armies(a: &Alive, tech: TechLevel, radius_km: f64, by_hand: &[ByHand]) -> Vec<StateArmy> {
    let r = &a.realms;
    // The towns of each state, the largest first.
    let mut towns: Vec<Vec<&Settlement>> = vec![Vec::new(); r.states.len()];
    for t in &a.society.settlements {
        if let Some(list) = towns.get_mut(r.state.nearest(t.id.cell_centre()) as usize) {
            list.push(t);
        }
    }
    let mut out: Vec<StateArmy> = (0..r.states.len()).map(|k| army(a, k, &towns[k], tech, radius_km)).collect();
    for h in by_hand {
        let Some(s) = out.iter_mut().find(|s| s.state == h.state) else { continue };
        let i = s.field.iter().position(|f| f.of == h.of);
        match (i, h.of, h.at, h.men) {
            (Some(i), _, _, Some(0)) => {
                s.field.remove(i);
            }
            (Some(i), ..) => {
                let f = &mut s.field[i];
                *f = Army { place: h.at.map_or(f.place, Place::At), men: h.men.unwrap_or(f.men), by_hand: true, ..*f };
            }
            (None, ArmyOf::New(_), Some(at), Some(men)) if men > 0 => s.field.push(Army { of: h.of, place: Place::At(at), men, by_hand: true }),
            // Its war is over.
            _ => {}
        }
    }
    for s in &mut out {
        // Only now: one that got its size by hand stays.
        s.field.retain(|f| f.men as f64 >= SMALLEST || f.by_hand && f.men > 0);
    }
    out.sort_by_key(|s| s.state);
    out
}

fn army(a: &Alive, k: usize, towns: &[&Settlement], tech: TechLevel, radius_km: f64) -> StateArmy {
    let r = &a.realms;
    let s = &r.states[k];
    let known = a.relations_of(s.id);
    let is_enemy = |stance: Stance| stance == Stance::War;
    // How far the state has gone from peace to war.
    let alarm = known.iter().map(|(_, r)| match r.stance {
        Stance::War => 1.0,
        Stance::Hostile => 1.0 / 3.0,
        Stance::Cold => 0.1,
        _ => 0.0,
    });
    let alarm = alarm.fold(0.0, f64::max);
    let mix = |[peace, war]: [f64; 2]| peace + (war - peace) * alarm;
    let rides = r.cultures.get(s.culture as usize).is_some_and(|c| c.way == WayOfLife::Nomads);
    let all = s.people * mix(share(tech)) / 1000.0 * if rides { RIDERS } else { 1.0 };
    let round = |men: f64| ((men / 10.0).round() * 10.0) as u32;

    // The borders with those it doesn't trust.
    let watched: Vec<(StateId, f64)> = known.iter().filter_map(|(o, r)| match r.stance {
        Stance::War | Stance::Hostile => Some((*o, 3.0)),
        Stance::Cold => Some((*o, 1.0)),
        _ => None,
    }).collect();
    let border_with = |other: StateId| {
        let o = r.states.iter().position(|t| t.id == other).unwrap_or(NOBODY as usize);
        r.state_borders.lines.iter().filter(move |b| b.kind == BorderKind::Land && [(b.left, b.right), (b.right, b.left)].iter().any(|&(p, q)| p as usize == k && q as usize == o))
    };
    let near = BORDER_KM / radius_km;
    let borders: Vec<(StateId, f64, Vec<&Vec<DVec3>>)> = watched.iter().map(|&(o, weight)| (o, weight, border_with(o).map(|b| &b.line).collect())).collect();
    let is_near = |at: DVec3, lines: &[&Vec<DVec3>]| lines.iter().flat_map(|l| l.windows(2)).any(|w| off(at, w[0], w[1]) < near);

    let mut found: Vec<(f64, Garrison)> = Vec::new();
    let marches: Vec<u32> = a.provinces_of(k).iter().filter(|p| p.kind == ProvinceKind::March).map(|p| p.id.0).collect();
    let over_sea = known.iter().find(|(o, r)| matches!(r.stance, Stance::War | Stance::Hostile) && border_with(*o).next().is_none());
    // The largest town ships sail from. Not by `Settlement::port`, which can go on a finer world.
    let sails = |id: u32| {
        let from = |knot: u32| a.routes.knots[knot as usize].town == Some(id);
        a.routes.sea.iter().any(|s| !s.river && s.ends.iter().any(|&e| from(e)))
    };
    let port = if over_sea.is_some() { towns.iter().find(|t| sails(t.id.0)) } else { None };
    for (n, t) in towns.iter().enumerate() {
        let mut reasons: Vec<(f64, GarrisonReason)> = Vec::new();
        if t.id.0 == s.id.0 {
            reasons.push((4.0, GarrisonReason::Seat));
        }
        if marches.contains(&t.id.0) {
            reasons.push((2.0, GarrisonReason::March));
        }
        let at = t.id.cell_centre();
        for (other, weight, lines) in &borders {
            if is_near(at, lines) {
                reasons.push((*weight, GarrisonReason::Border(*other)));
                // What is there to hold on the roads from here?
                if let Some(is_pass) = holds(a, t.id.0, *other) {
                    // A little heavier than the border itself, or it would never be the one told.
                    reasons.push((weight + 0.1, if is_pass { GarrisonReason::Pass(*other) } else { GarrisonReason::Crossing(*other) }));
                }
            }
        }
        if let (Some(p), Some((other, _))) = (port, over_sea)
            && p.id == t.id
        {
            reasons.push((2.0, GarrisonReason::Harbour(*other)));
        }
        if n < 3 {
            reasons.push((1.0, GarrisonReason::LargeTown));
        }
        let weight = reasons.iter().map(|r| r.0).sum::<f64>();
        if let Some(&(_, reason)) = reasons.iter().max_by(|p, q| p.0.total_cmp(&q.0)) {
            found.push((weight, Garrison { town: t.id, men: 0, reason }));
        }
    }
    found.sort_by(|p, q| q.0.total_cmp(&p.0).then(p.1.town.0.cmp(&q.1.town.0)));
    found.truncate(GARRISONS + (s.people / PEOPLE_PER_GARRISON) as usize);

    let enemies: Vec<StateId> = known.iter().filter(|(_, r)| is_enemy(r.stance)).map(|e| e.0).collect();
    let marching = if enemies.is_empty() && !s.great { 0.0 } else { 1.0 - mix(HELD) };
    let held = all * (1.0 - marching);
    let sum: f64 = found.iter().map(|f| f.0).sum::<f64>().max(1.0);
    let population = |id: SettlementId| towns.iter().find(|t| t.id == id).map_or(0.0, |t| t.population as f64);
    let mut garrisons: Vec<Garrison> = found.iter().map(|&(weight, g)| (g, (held * (1.0 - POSTS) * weight / sum).min(population(g.town) / 3.0))).filter(|g| g.1 >= SMALLEST).map(|(g, men)| Garrison { men: round(men), ..g }).collect();
    garrisons.sort_by_key(|g| (std::cmp::Reverse(g.men), g.town.0));
    let listed: u32 = garrisons.iter().map(|g| g.men).sum();

    let seat = Place::Town(SettlementId(s.id.0));
    let mut field = Vec::new();
    if enemies.is_empty() {
        field.push(Army { of: ArmyOf::AtHome, place: seat, men: round(all * marching), by_hand: false });
    }
    let strength = |id: StateId| r.states.iter().find(|t| t.id == id).map_or(1.0, |t| t.people.max(1.0));
    let against: f64 = enemies.iter().map(|&e| strength(e)).sum();
    for &e in &enemies {
        let lines: Vec<&Vec<DVec3>> = border_with(e).map(|b| &b.line).collect();
        let goal = SettlementId(e.0).cell_centre();
        let nearest = |t: &&&Settlement| order(t.id.cell_centre().dot(goal));
        // The town by the border that is nearest to the enemy's seat; over the sea, the largest port.
        let by_border = towns.iter().filter(|t| is_near(t.id.cell_centre(), &lines)).max_by_key(nearest);
        let town = if lines.is_empty() { port } else { by_border.or(towns.iter().max_by_key(nearest)) };
        let place = town.map_or(seat, |t| Place::Town(t.id));
        field.push(Army { of: ArmyOf::Against(e), place, men: round(all * marching * strength(e) / against), by_hand: false });
    }
    StateArmy { state: s.id, garrisons, posts: round((held - listed as f64).max(0.0)), field }
}

/// A number whose order is that of these values from -1 to 1.
fn order(x: f64) -> i64 {
    (x * 1e15) as i64
}

/// Is there a pass (`true`) or a river crossing (`false`) on a road from this town to that state?
fn holds(a: &Alive, town: u32, other: StateId) -> Option<bool> {
    let r = &a.routes;
    let in_other = |knot: u32| {
        let k = r.knots[knot as usize];
        let at = k.town.map_or(k.at, |id| SettlementId(id).cell_centre());
        a.state_at(at).is_some_and(|s| s.id == other)
    };
    let leads = |road: u32| {
        let [p, q] = r.roads[road as usize].ends;
        [(p, q), (q, p)].iter().any(|&(from, to)| r.knots[from as usize].town == Some(town) && in_other(to))
    };
    if r.passes.iter().any(|p| leads(p.road)) {
        return Some(true);
    }
    r.crossings.iter().any(|c| leads(c.road)).then_some(false)
}

/// Angle from `p` to the stretch from `a` to `b`, all close together.
fn off(p: DVec3, a: DVec3, b: DVec3) -> f64 {
    let along = b - a;
    let t = ((p - a).dot(along) / along.length_squared().max(1e-18)).clamp(0.0, 1.0);
    p.distance(a + along * t)
}

impl Alive {
    pub fn army(&self, state: StateId) -> Option<&StateArmy> {
        self.armies.iter().find(|a| a.state == state)
    }

    pub fn army_at(&self, army: &Army) -> Option<DVec3> {
        match army.place {
            Place::At(d) => Some(d),
            Place::Town(id) => self.society.settlements.iter().find(|t| t.id == id).map(|t| t.dir),
        }
    }

    /// The garrison of this town, with its state.
    pub fn garrison(&self, town: u32) -> Option<(StateId, &Garrison)> {
        self.armies.iter().find_map(|s| Some((s.state, s.garrisons.iter().find(|g| g.town.0 == town)?)))
    }

    /// "watches the border with Kigeld".
    pub fn garrison_words(&self, reason: GarrisonReason) -> String {
        let name = |id: StateId| self.name(Kind::State, id.0).map_or("?", |n| n.text.as_str());
        match reason {
            GarrisonReason::Seat => "guards the seat of the state".into(),
            GarrisonReason::March => "guards the march".into(),
            GarrisonReason::Border(s) => format!("watches the border with {}", name(s)),
            GarrisonReason::Pass(s) => format!("holds the pass on the border with {}", name(s)),
            GarrisonReason::Crossing(s) => format!("holds the river crossing on the border with {}", name(s)),
            GarrisonReason::Harbour(s) => format!("guards the harbour against {}", name(s)),
            GarrisonReason::LargeTown => "keeps order in a large town".into(),
        }
    }

    /// "facing Kigeld", "at home", or nothing for one raised by hand.
    pub fn army_words(&self, army: &Army) -> String {
        match army.of {
            ArmyOf::AtHome => "at home".into(),
            ArmyOf::Against(s) => format!("facing {}", self.name(Kind::State, s.0).map_or("?", |n| n.text.as_str())),
            ArmyOf::New(_) => String::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::{AliveEdits, HandArmy, set_names, settle_again, tests::peopled_world};

    /// `a` with these two states at that stance, whatever they were.
    fn with(a: &Alive, by_hand: &[([StateId; 2], Stance)], tech: TechLevel) -> Alive {
        let mut a = a.clone();
        a.relations = super::super::relations::relations(&a, 7, 6.371e6, by_hand);
        a.armies = armies(&a, tech, 6371.0, &[]);
        a
    }

    #[test]
    fn armies_fit_their_states() {
        let w = peopled_world();
        for tech in [TechLevel::EarlyFarming, TechLevel::Medieval, TechLevel::EarlyIndustrial] {
            let a = with(w.alive.as_ref().unwrap(), &[], tech);
            assert_eq!(a.armies.len(), a.realms.states.len());
            for (s, x) in a.realms.states.iter().map(|s| (s, a.army(s.id).unwrap())) {
                let share = x.soldiers() as f64 / s.people.max(1.0);
                assert!(share <= 0.0251 * RIDERS, "{share}");
                let mine = |id: SettlementId| a.state_at(id.cell_centre()).is_some_and(|o| o.id == s.id);
                for g in &x.garrisons {
                    let t = a.society.settlements.iter().find(|t| t.id == g.town).unwrap();
                    assert!(mine(g.town) && g.men >= 50 && g.men <= t.population / 3 + 10);
                    assert!(!a.garrison_words(g.reason).contains('?'));
                }
                // One army for each enemy, in a town of its own state.
                let wars: Vec<StateId> = a.relations_of(s.id).iter().filter(|r| r.1.stance == Stance::War).map(|r| r.0).collect();
                for f in &x.field {
                    let Place::Town(id) = f.place else { panic!("in the open") };
                    assert!(mine(id) && match f.of {
                        ArmyOf::Against(e) => wars.contains(&e),
                        ArmyOf::AtHome => wars.is_empty() && s.great,
                        ArmyOf::New(_) => false,
                    });
                }
            }
        }
    }

    #[test]
    fn a_war_calls_up_soldiers() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        // The two largest that share a border.
        let people = |id: StateId| a.realms.states.iter().find(|s| s.id == id).unwrap().people;
        let r = a.relations.iter().max_by(|p, q| people(p.states[0]).min(people(p.states[1])).total_cmp(&people(q.states[0]).min(people(q.states[1])))).unwrap();
        let rest: Vec<([StateId; 2], Stance)> = a.relations.iter().map(|x| (x.states, Stance::Friendly)).filter(|x| x.0 != r.states).collect();
        let at = |stance| with(a, &[rest.clone(), vec![(r.states, stance)]].concat(), TechLevel::Medieval);
        let (peace, war) = (at(Stance::Friendly), at(Stance::War));
        let [p, q] = r.states;
        let (before, after) = (peace.army(p).unwrap(), war.army(p).unwrap());
        assert!(after.soldiers() > 2 * before.soldiers());
        assert!(after.field.iter().any(|f| f.of == ArmyOf::Against(q)) && before.field.iter().all(|f| f.of == ArmyOf::AtHome));
    }

    #[test]
    fn armies_by_hand() {
        let mut w = peopled_world();
        let before = w.alive.clone().unwrap();
        let of = before.armies.iter().find(|x| !x.field.is_empty()).unwrap();
        let (state, first) = (of.state, of.field[0]);
        let there = DVec3::new(0.0, 0.6, 0.8);
        let mut edits = AliveEdits::default();
        assert!(edits.add_army(&w, StateId(1), there, 500).is_err());
        edits.change_army(&w, state, first.of, Some(there), None).unwrap();
        edits.change_army(&w, state, first.of, None, Some(4000)).unwrap();
        let new = edits.add_army(&w, state, there, 700).unwrap();
        assert_eq!(edits.armies.len(), 2);
        set_names(&mut w, &edits);
        let a = w.alive.as_ref().unwrap();
        let find = |a: &Alive, of| a.army(state).unwrap().field.iter().find(|f| f.of == of).copied();
        assert_eq!(find(a, first.of), Some(Army { place: Place::At(there), men: 4000, by_hand: true, ..first }));
        assert_eq!(find(a, new).unwrap().men, 700);
        assert!(a.names == before.names && a.armies.iter().zip(&before.armies).all(|(x, y)| x == y || x.state == state));
        assert!(settle_again(&w, &w.params.alive, &|_| true).unwrap().armies == a.armies);
        let back = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
        assert!(back.alive.unwrap().armies == a.armies);
        // Gone, and one of them back.
        edits.change_army(&w, state, new, None, Some(0)).unwrap();
        edits.change_army(&w, state, first.of, None, Some(0)).unwrap();
        assert_eq!(edits.armies.len(), 1);
        set_names(&mut w, &edits);
        assert_eq!(find(w.alive.as_ref().unwrap(), first.of), None);
        assert_eq!(edits.waiting(&w).armies, 0);
        assert!(edits.change_army(&w, state, new, Some(there), None).is_err(), "it is gone");
        // Also when none is left to see.
        assert!(edits.has_armies(&w, state));
        edits.reset_armies(&w, state);
        assert!(!edits.has_armies(&w, state));
        set_names(&mut w, &edits);
        assert!(w.alive.as_ref().unwrap().armies == before.armies);
        // Rubbish from a file moves nothing and overflows nothing.
        edits.armies = vec![HandArmy { seed: w.params.tectonics.seed, state, of: first.of, at: Some(DVec3::ZERO), men: Some(u32::MAX) }, HandArmy { seed: w.params.tectonics.seed, state, of: ArmyOf::New(u32::MAX), at: Some(there), men: Some(u32::MAX) }];
        set_names(&mut w, &edits);
        let a = w.alive.as_ref().unwrap();
        assert_eq!(find(a, first.of), Some(Army { men: MOST, by_hand: true, ..first }));
        assert!(a.army(state).unwrap().soldiers() >= 2 * MOST);
        assert_eq!(edits.add_army(&w, state, there, 5), Ok(ArmyOf::New(1)));
        crate::file::from_file(&crate::file::to_file(&w)).unwrap();
    }
}
