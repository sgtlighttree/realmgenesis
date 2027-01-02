//! The coats of arms of the states (docs/design/alive-world-powers.md §4). Drawn once and then
//! kept, like names: a road far away repaints no banner.

use super::landmarks::LandmarkKind;
use super::religion::Belief;
use super::trade::Good;
use super::{Alive, Landmark, Religion, Trade};
use rg_arms::{Arms, Charge, Facts, Shield, design};
use rg_climate::Koppen;
use rg_realms::{NOBODY, Realms, State, StateId, WayOfLife};
use rg_settle::{PortKind, Society};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// How many times to draw lots again when another state has the same.
const TRIES: u64 = 20;
/// A volcano or bridge this close is the town's.
const NEAR_KM: f64 = 150.0;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StateArms {
    pub state: StateId,
    /// As drawn for the state itself.
    pub own: Arms,
    /// What the symbol on them stands for: "its harbour". Empty when it stands for nothing.
    pub why: String,
    /// As shown: by hand, or its own, for a vassal with a chief from its overlord.
    pub shown: Arms,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub by_hand: bool,
}

impl StateArms {
    /// "Ship for its harbour". Not for arms by hand: only their maker knows.
    pub fn meaning(&self) -> Option<String> {
        // An overlord's chief may have covered it.
        let on_it = |c: Charge| symbol(&self.shown) == Some(c) || self.shown.band.is_some_and(|b| b.upon.is_some_and(|u| u.0 == c));
        let c = symbol(&self.own).filter(|&c| !self.by_hand && !self.why.is_empty() && on_it(c))?;
        let word = c.word();
        Some(format!("{}{} for {}", word[..1].to_uppercase(), &word[1..], self.why))
    }
}

/// All that arms are made from, on Normal's ground.
pub(super) struct Input<'a> {
    pub seed: u64,
    pub radius_km: f64,
    pub society: &'a Society,
    pub realms: &'a Realms,
    pub trade: &'a Trade,
    pub religions: &'a [Religion],
    pub landmarks: &'a [Landmark],
}

/// One for each state, sorted by its id. States that had arms keep them, wherever their seat is
/// now. `before`: the arms, and the states whose they are.
///
/// Those that are new get what the seat's own surroundings suggest, whatever the others have (but
/// for two with the very same): so a state that comes back with "undo" has its old arms again.
pub(super) fn arms(i: &Input, before: (&[StateArms], &[State])) -> Vec<StateArms> {
    let mut out: BTreeMap<StateId, StateArms> = BTreeMap::new();
    for s in &i.realms.states {
        // The same state is the one that began in the same place.
        let first = |s: &State| s.moved_from.unwrap_or(s.id);
        let same = before.1.iter().filter(|o| first(o) == first(s));
        // A new one can stand where another began.
        let same = same.max_by_key(|o| (o.id == s.id, o.moved_from.is_some()));
        if let Some(old) = same.and_then(|o| before.0.iter().find(|a| a.state == o.id)) {
            out.insert(s.id, StateArms { state: s.id, ..old.clone() });
        }
    }
    let mut taken: BTreeSet<String> = out.values().map(|a| look(&a.own)).collect();
    let mut new: Vec<usize> = (0..i.realms.states.len()).filter(|&k| !out.contains_key(&i.realms.states[k].id)).collect();
    new.sort_by_key(|&k| i.realms.states[k].id);
    for k in new {
        let s = &i.realms.states[k];
        let (facts, reasons) = facts(i, k);
        let first = luck(i.seed, s.moved_from.unwrap_or(s.id));
        let own = (0..TRIES).map(|n| design(&facts, first.wrapping_add(n))).find(|a| !taken.contains(&look(a))).unwrap_or_else(|| design(&facts, first));
        taken.insert(look(&own));
        let on_it = symbol(&own);
        let why = on_it.and_then(|c| reasons.iter().find(|r| r.0 == c)).map_or(String::new(), |r| r.1.to_string());
        out.insert(s.id, StateArms { state: s.id, own, why, shown: own, by_hand: false });
    }
    out.into_values().collect()
}

/// What to show of each: those by hand, and the overlords' signs on those of their vassals.
pub(super) fn show(arms: &mut [StateArms], realms: &Realms, by_hand: &[(StateId, Arms, bool)]) {
    for a in arms.iter_mut() {
        let hand = by_hand.iter().find(|h| h.0 == a.state);
        a.by_hand = hand.is_some();
        a.shown = hand.map_or(a.own, |h| h.1);
    }
    let lords: Vec<(StateId, StateId)> = realms.states.iter().filter_map(|s| Some((s.id, realms.states[s.overlord? as usize].id))).collect();
    let free: Vec<(StateId, Arms)> = arms.iter().map(|a| (a.state, a.shown)).collect();
    let is_made = |id: StateId| by_hand.iter().any(|h| h.0 == id && !h.2);
    for a in arms.iter_mut().filter(|a| !is_made(a.state)) {
        let lord = lords.iter().find(|l| l.0 == a.state).and_then(|l| free.iter().find(|f| f.0 == l.1));
        if let Some((_, lord)) = lord {
            a.shown = a.shown.under(lord);
        }
    }
}

impl Alive {
    pub fn arms(&self, state: StateId) -> Option<&StateArms> {
        self.arms.iter().find(|a| a.state == state)
    }

    /// Other arms for this state, from the same facts: the `n`th draw. For "New arms".
    /// Without the overlord's sign of a vassal.
    pub fn other_arms(&self, seed: u64, radius_km: f64, state: StateId, n: u64) -> Option<Arms> {
        let k = self.realms.states.iter().position(|s| s.id == state)?;
        let i = Input { seed, radius_km, society: &self.society, realms: &self.realms, trade: &self.trade, religions: &self.religions, landmarks: &self.landmarks };
        let start = luck(seed, state).wrapping_add(1000 * (n + 1));
        let is_free = |a: &Arms| !self.arms.iter().any(|b| look(&b.shown) == look(a));
        let facts = facts(&i, k).0;
        (0..TRIES).map(|t| design(&facts, start.wrapping_add(t))).find(is_free)
    }
}

/// Two shields of another form with the same on them are the same arms.
fn look(a: &Arms) -> String {
    rg_arms::blazon(a)
}

/// The symbol that stands for the place, not the small ones around it.
fn symbol(a: &Arms) -> Option<Charge> {
    a.charges.map(|c| c.charge).or(a.band.and_then(|b| b.upon).or(a.chief.and_then(|c| c.upon)).map(|u| u.0))
}

fn luck(seed: u64, state: StateId) -> u64 {
    seed.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (state.0 as u64).wrapping_mul(0xD6E8_FEB8_6659_FD93)
}

type Reasons = Vec<(Charge, &'static str)>;

/// What there is at the seat of state `k`, and what each symbol would stand for.
fn facts(i: &Input, k: usize) -> (Facts, Reasons) {
    let state = &i.realms.states[k];
    let mut symbols: Vec<(Charge, f64)> = Vec::new();
    let mut reasons: Reasons = Vec::new();
    let mut add = |why: &'static str, weight: f64, charges: &[Charge]| {
        for &c in charges {
            // The first reason is the one told.
            match symbols.iter_mut().find(|s| s.0 == c) {
                Some(s) => s.1 += weight / charges.len() as f64,
                None => {
                    symbols.push((c, weight / charges.len() as f64));
                    reasons.push((c, why));
                }
            }
        }
    };
    let culture = i.realms.cultures.get(state.culture as usize).filter(|_| state.culture != NOBODY);
    let town = i.society.settlements.iter().position(|t| t.id.0 == state.id.0);
    let mut out = Facts::default();
    use Charge::*;
    let is_near = |l: &&Landmark, km: f64| !l.gone && l.at.angle_between(state.seat) * i.radius_km < km;
    if i.landmarks.iter().filter(|l| l.kind == LandmarkKind::Volcano).any(|l| is_near(&l, NEAR_KM)) {
        add("the volcano nearby", 3.0, &[Flame, Mountain]);
    }
    if i.landmarks.iter().filter(|l| l.kind == LandmarkKind::Bridge).any(|l| is_near(&l, NEAR_KM * 0.4)) {
        add("its bridge", 3.0, &[Bridge]);
    }
    if let Some(r) = i.religions.iter().find(|r| r.id.city() == Some(state.id.0)) {
        let signs: &[Charge] = match r.belief {
            Belief::OneGod => &[Sun, Key],
            Belief::ManyGods => &[Star, Bell],
            Belief::TwoPowers => &[Crescent, Flame],
            Belief::Teaching => &[Book, Wheel],
            Belief::Spirits | Belief::Ancestors => &[Tree, Crescent],
        };
        add("the religion that began there", 4.0, signs);
    }
    if let Some(t) = town.map(|t| &i.society.settlements[t]) {
        match t.port.map(|p| p.kind) {
            Some(PortKind::Sea) => add("its harbor", 3.0, &[Ship, Anchor, Shell]),
            Some(PortKind::Lake) => add("the lake", 2.0, &[Fish, Shell]),
            _ => {}
        }
        out.river = t.discharge_m3s > 0.0;
        if t.elevation_m > 1200.0 {
            add("the heights around it", 3.0, &[Mountain]);
        }
        if t.rank <= 5 {
            add("one of the largest cities in the world", 3.0, &[Crown, Castle]);
        }
        let code = Koppen::from_u8(t.koppen).map_or("", |k| k.code());
        if code.starts_with('D') || code.starts_with("Cf") || code.starts_with("Af") || code.starts_with("Am") {
            out.forest = true;
            add("the forests", 1.5, if code.starts_with('D') { &[PineTree] } else { &[Tree, Leaf] });
        }
        if code.starts_with("BW") {
            add("the desert sun", 2.0, &[Sun]);
        }
    }
    let market = town.and_then(|t| i.trade.markets.get(t));
    for (n, deal) in market.into_iter().flat_map(|m| &m.sells).enumerate() {
        let (why, signs): (_, &[Charge]) = match deal.good {
            Good::Grain => ("its grain", &[Sheaf, Sickle]),
            Good::Cattle => ("its cattle", &[Horn]),
            Good::Horses => ("its horses", &[Horseshoe]),
            Good::Timber => ("its timber", &[Axe, Tree]),
            Good::Furs => ("its hunters", &[Bow, Arrow]),
            Good::Fish => ("its fishermen", &[Fish]),
            Good::Wine => ("its wine", &[Grapes, Cup]),
            Good::OliveOil => ("its olive trees", &[Tree]),
            Good::Incense => ("its incense", &[Flame]),
            Good::Stone => ("its quarries", &[Pick, Tower]),
            Good::Iron => ("its iron", &[Hammer, Sword]),
            Good::Copper => ("its copper", &[Bell, Hammer]),
            Good::Silver => ("its silver", &[Cup, Pick]),
            Good::Crafts => ("its craftsmen", &[Hammer, Key, Wheel]),
            Good::Tin => ("its tin", &[Bell, Pick]),
            Good::Gold => ("its gold", &[Roundel, Crown, Pick]),
            Good::Gems => ("its gems", &[Lozenge, Crown]),
            Good::Coal => ("its coal", &[Pick, Flame]),
            Good::Pottery => ("its potters", &[Cup, Flame]),
            Good::Wool | Good::Salt | Good::Cotton | Good::Silk | Good::Spices => continue,
        };
        add(why, 2.0 / (n + 1) as f64, signs);
    }
    if let Some(c) = culture {
        let (why, signs): (_, &[Charge]) = match c.way {
            WayOfLife::Farmers => ("a people of farmers", &[Sheaf, Sickle, Rose]),
            WayOfLife::RiverPeople => ("a people of the rivers", &[Fish, Bridge]),
            WayOfLife::Seafarers => ("a people of seafarers", &[Ship, Shell, Star]),
            WayOfLife::Highlanders => ("a people of the mountains", &[Mountain, Axe, Tower]),
            WayOfLife::Nomads => ("a people of riders", &[Horseshoe, Bow, Sun]),
            WayOfLife::Woodlanders => ("a people of the forests", &[Leaf, PineTree, Arrow]),
        };
        add(why, 1.5, signs);
        // One form for each family of cultures. The first is the one everybody knows.
        let family = i.realms.cultures[c.family as usize].id.0;
        let forms = [Shield::Heater, Shield::Heater, Shield::Round, Shield::Oval, Shield::Kite, Shield::Banner];
        out.shield = forms[(family.wrapping_mul(0x9E37_79B9) >> 16) as usize % forms.len()];
    }
    add("", 1.0, &[Sword, Tower, FleurDeLis, Trefoil, Annulet]);
    out.symbols = symbols;
    (out, reasons)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::{AliveEdits, AliveParams, set_names, settle_again, tests::peopled_world};

    #[test]
    fn arms_are_kept() {
        let mut w = peopled_world();
        let before = w.alive.clone().unwrap();
        let states = &before.realms.states;
        assert_eq!(before.arms.len(), states.len());
        assert!(before.arms.is_sorted_by(|a, b| a.state < b.state));
        assert!(before.arms.iter().all(|a| a.own.is_clear() && a.shown.is_clear()));
        let looks: BTreeSet<String> = before.arms.iter().map(|a| look(&a.own)).collect();
        assert_eq!(looks.len(), states.len(), "two with the same arms");
        assert!(before.arms.iter().filter(|a| !a.why.is_empty()).count() * 2 > states.len());

        // By hand, and back.
        let id = states[0].id;
        let other = before.other_arms(7, 6371.0, id, 0).unwrap();
        assert!(before.other_arms(7, 6371.0, id, 1).unwrap() != other);
        let mut edits = AliveEdits::default();
        assert!(edits.set_arms(&w, StateId(1), Some(other), false).is_err());
        edits.set_arms(&w, id, Some(other), false).unwrap();
        set_names(&mut w, &edits);
        w.params.alive.edits = edits.clone();
        let now = w.alive.as_ref().unwrap();
        assert!(now.arms(id).unwrap().by_hand && now.arms(id).unwrap().shown == other);
        assert!(now.names == before.names && now.relations == before.relations);
        let k = states.iter().position(|s| s.id == id).unwrap();
        let touched = |a: &&StateArms| a.state == id || states.iter().any(|s| s.id == a.state && s.overlord == Some(k as u16));
        assert!(now.arms.iter().zip(&before.arms).filter(|(a, _)| !touched(a)).all(|(a, b)| a == b));
        let back = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
        assert!(back.alive.unwrap().arms == now.arms && back.params.alive.edits.arms == edits.arms);
        assert!(settle_again(&w, &w.params.alive, &|_| true).unwrap().arms == now.arms);

        // Another state goes: nobody else's arms change, but for its vassals.
        let k = states.iter().rposition(|s| s.id != id && states.iter().all(|t| t.overlord.is_none_or(|o| states[o as usize].id != s.id))).unwrap();
        edits.set_state(&w, states[k].id.0, false);
        let less = settle_again(&w, &AliveParams { edits: edits.clone(), ..w.params.alive.clone() }, &|_| true).unwrap();
        for a in &less.arms {
            assert!(now.arms(a.state).is_none_or(|b| b.own == a.own && b.why == a.why));
        }
        assert!(less.arms(states[k].id).is_none());
        // It comes back with what it had, though nobody remembers it.
        let mut without = w.clone();
        without.alive = Some(less);
        without.params.alive.edits = edits.clone();
        let again = settle_again(&without, &w.params.alive, &|_| true).unwrap();
        assert!(again.arms == now.arms);
        edits.set_arms(&w, id, None, false).unwrap();
        assert!(edits.arms.is_empty());
        set_names(&mut w, &AliveEdits::default());
        assert!(w.alive.unwrap().arms == before.arms);
    }

    #[test]
    fn vassals_carry_their_overlords_sign() {
        let w = peopled_world();
        let mut a = w.alive.unwrap();
        a.realms.states.iter_mut().for_each(|s| s.overlord = None);
        a.realms.states[1].overlord = Some(0);
        let (lord, vassal) = (a.realms.states[0].id, a.realms.states[1].id);
        let mut list = a.arms.clone();
        show(&mut list, &a.realms, &[]);
        let of = |list: &[StateArms], id| list.iter().find(|a| a.state == id).unwrap().clone();
        let v = of(&list, vassal);
        assert!(v.shown == v.own.under(&of(&list, lord).shown) && v.shown.chief.is_some() && v.shown.is_clear());
        // Arms by hand are shown as they are, and the vassal's follow its overlord's.
        let other = a.other_arms(7, 6371.0, lord, 3).unwrap();
        show(&mut list, &a.realms, &[(lord, other, false)]);
        assert!(of(&list, vassal).shown == v.own.under(&other));
        show(&mut list, &a.realms, &[(vassal, other, false)]);
        assert!(of(&list, vassal).shown == other);
        // "New arms" for the vassal, though, stay under its overlord.
        show(&mut list, &a.realms, &[(vassal, other, true)]);
        assert!(of(&list, vassal).by_hand && of(&list, vassal).shown == other.under(&of(&list, lord).shown));
    }
}
