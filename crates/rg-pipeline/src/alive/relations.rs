//! How the states stand with their neighbours, and why (docs/design/alive-world-powers.md §2).
//! Worked out from the finished people alone, so a change by hand needs no new settling.

use super::rg_realms::{BorderKind, NOBODY, StateId};
use super::rg_settle::SettlementId;
use super::{Alive, rg_names::Kind};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// States that no land border joins know each other over their shortest sea routes: so many.
const SEA_ROUTES: usize = 3;
/// Above this share of rivers and mountains a border settles itself.
const NATURAL: f64 = 0.6;
const LONG_KM: f64 = 500.0;
/// So many times the people, and the smaller one has reason to worry.
const UNEQUAL: f64 = 4.0;

/// From worst to best.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Stance {
    War,
    Hostile,
    Cold,
    Neutral,
    Friendly,
    Allied,
}

impl Stance {
    pub const ALL: [Stance; 6] = [Stance::War, Stance::Hostile, Stance::Cold, Stance::Neutral, Stance::Friendly, Stance::Allied];

    pub fn word(self) -> &'static str {
        match self {
            Stance::War => "At war",
            Stance::Hostile => "Hostile",
            Stance::Cold => "Cold",
            Stance::Neutral => "Neutral",
            Stance::Friendly => "Friendly",
            Stance::Allied => "Allied",
        }
    }

    fn of(points: i32) -> Stance {
        match points {
            ..=-5 => Stance::War,
            -4..=-3 => Stance::Hostile,
            -2..=-1 => Stance::Cold,
            0..=2 => Stance::Neutral,
            3 => Stance::Friendly,
            4.. => Stance::Allied,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Reason {
    SameCulture,
    /// Two cultures of one family.
    KinCulture,
    SameReligion,
    /// Two founded religions.
    OtherReligion,
    /// One split from the other.
    SplitReligion,
    NaturalBorder,
    OpenBorder { km: f64 },
    /// Provinces (`ProvinceId`) of the other state whose seats are of this one's culture.
    Claim { by: StateId, provinces: Vec<u32> },
    Unequal { stronger: StateId },
    /// Old stories: luck.
    History,
    /// A vassal in its overlord's war; the overlord.
    Overlord(StateId),
}

/// Two states that know each other. Overlord and vassal aren't listed: see `State::overlord`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Relation {
    /// The smaller id first.
    pub states: [StateId; 2],
    pub stance: Stance,
    /// What it adds up from, with points; the heaviest first. Also there when `by_hand`.
    pub reasons: Vec<(Reason, i32)>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub by_hand: bool,
}

impl Relation {
    /// The other one, if `id` is one of the two.
    pub fn with(&self, id: StateId) -> Option<StateId> {
        let [p, q] = self.states;
        if p == id { Some(q) } else { (q == id).then_some(p) }
    }
}

pub fn pair(p: StateId, q: StateId) -> [StateId; 2] {
    if p < q { [p, q] } else { [q, p] }
}

/// The border two states share.
#[derive(Default)]
struct Shared {
    km: f64,
    natural_km: f64,
}

/// Sorted by `Relation::states`. `by_hand`: also of states that don't touch.
pub(super) fn relations(a: &Alive, seed: u64, radius_m: f64, by_hand: &[([StateId; 2], Stance)]) -> Vec<Relation> {
    let states = &a.realms.states;
    let mut pairs: BTreeMap<(usize, usize), Shared> = BTreeMap::new();
    for b in a.realms.state_borders.lines.iter().filter(|b| b.kind == BorderKind::Land && b.left != NOBODY && b.right != NOBODY && b.left != b.right) {
        let (p, q) = (b.left.min(b.right) as usize, b.left.max(b.right) as usize);
        let km = b.line.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>() * radius_m / 1000.0;
        let s = pairs.entry((p, q)).or_default();
        (s.km, s.natural_km) = (s.km + km, s.natural_km + km * b.natural);
    }
    for (p, q) in over_sea(a) {
        pairs.entry((p, q)).or_default();
    }
    let at = |id: StateId| states.iter().position(|s| s.id == id);
    for (ids, _) in by_hand {
        if let (Some(p), Some(q)) = (at(ids[0]), at(ids[1])) && p != q {
            pairs.entry((p.min(q), p.max(q))).or_default();
        }
    }
    // Overlord and vassal: another kind of bond.
    let lord = |k: usize| states[k].overlord.map_or(k, |o| o as usize);
    pairs.retain(|&(p, q), _| lord(p) != q && lord(q) != p);

    let hand = |p: usize, q: usize| by_hand.iter().rev().find(|h| h.0 == pair(states[p].id, states[q].id)).map(|h| h.1);
    let mut found: BTreeMap<(usize, usize), Relation> = BTreeMap::new();
    for (&(p, q), shared) in &pairs {
        let mut reasons = reasons(a, seed, p, q, shared);
        reasons.sort_by_key(|r| -r.1.abs());
        let set = hand(p, q);
        let stance = set.unwrap_or_else(|| Stance::of(reasons.iter().map(|r| r.1).sum()));
        found.insert((p, q), Relation { states: pair(states[p].id, states[q].id), stance, reasons, by_hand: set.is_some() });
    }
    // Vassals go to war with their overlords, and never alone.
    let wars: BTreeSet<(usize, usize)> = found.iter().filter(|(k, r)| r.stance == Stance::War && lord(k.0) == k.0 && lord(k.1) == k.1).map(|(k, _)| *k).collect();
    for (&(p, q), r) in found.iter_mut().filter(|(_, r)| !r.by_hand) {
        let (lp, lq) = (lord(p), lord(q));
        if (lp, lq) == (p, q) {
            continue;
        }
        if wars.contains(&(lp.min(lq), lp.max(lq))) {
            r.stance = Stance::War;
            let led = if lp != p { lp } else { lq };
            r.reasons.insert(0, (Reason::Overlord(states[led].id), 0));
        } else {
            r.stance = r.stance.max(if lp == lq { Stance::Cold } else { Stance::Hostile });
        }
    }
    let mut out: Vec<Relation> = found.into_values().collect();
    out.sort_by_key(|r| r.states);
    out
}

/// Pairs of states (by index) that sea routes join: for each state the nearest few. Distances are
/// between the cells of the two ports: the length of a route differs a little on a finer world.
fn over_sea(a: &Alive) -> BTreeSet<(usize, usize)> {
    let owner = |knot: u32| {
        let at = SettlementId(a.routes.knots[knot as usize].town?).cell_centre();
        let k = a.realms.state.nearest(at);
        (k != NOBODY).then_some((k as usize, at))
    };
    // The shortest between each two.
    let mut far: BTreeMap<(usize, usize), f64> = BTreeMap::new();
    for s in a.routes.sea.iter().filter(|s| !s.river) {
        if let (Some((p, at)), Some((q, to))) = (owner(s.ends[0]), owner(s.ends[1])) && p != q {
            let best = far.entry((p.min(q), p.max(q))).or_insert(f64::INFINITY);
            *best = best.min(at.distance_squared(to));
        }
    }
    let mut out = BTreeSet::new();
    for k in 0..a.realms.states.len() {
        let mut mine: Vec<_> = far.iter().filter(|(p, _)| p.0 == k || p.1 == k).collect();
        mine.sort_by(|p, q| p.1.total_cmp(q.1).then(p.0.cmp(q.0)));
        out.extend(mine.into_iter().take(SEA_ROUTES).map(|(p, _)| *p));
    }
    out
}

fn reasons(a: &Alive, seed: u64, p: usize, q: usize, shared: &Shared) -> Vec<(Reason, i32)> {
    let r = &a.realms;
    let (s, t) = (&r.states[p], &r.states[q]);
    let mut out = Vec::new();
    if s.culture != NOBODY && t.culture != NOBODY {
        if s.culture == t.culture {
            out.push((Reason::SameCulture, 2));
        } else if r.cultures[s.culture as usize].family == r.cultures[t.culture as usize].family {
            out.push((Reason::KinCulture, 1));
        }
    }
    let faith = |s: StateId| a.religions.get(a.religion.nearest(SettlementId(s.0).cell_centre()) as usize);
    if let (Some(f), Some(g)) = (faith(s.id), faith(t.id)) {
        let from = |f: &super::Religion, g: &super::Religion| f.parent.is_some_and(|p| a.religions[p as usize].id == g.id);
        if f.id == g.id {
            out.push((Reason::SameReligion, 1));
        } else if from(f, g) || from(g, f) {
            out.push((Reason::SplitReligion, -1));
        } else if f.id.city().is_some() && g.id.city().is_some() {
            out.push((Reason::OtherReligion, -2));
        }
    }
    if shared.km > 0.0 && shared.natural_km > NATURAL * shared.km {
        out.push((Reason::NaturalBorder, 1));
    }
    let open_km = shared.km - shared.natural_km;
    if open_km > LONG_KM {
        out.push((Reason::OpenBorder { km: open_km.round() }, -1));
    }
    if shared.km > 0.0 && s.culture != t.culture {
        for (by, holder, k) in [(s, t, q), (t, s, p)] {
            // The seat of the state itself is no part of it that others could ask for.
            let is_kin = |id: u32| by.culture != NOBODY && r.culture.nearest(SettlementId(id).cell_centre()) == by.culture;
            let provinces: Vec<u32> = r.provinces.iter().filter(|v| v.state as usize == k && v.id.0 != holder.id.0 && is_kin(v.id.0)).map(|v| v.id.0).collect();
            if !provinces.is_empty() {
                let points = -(provinces.len().min(3) as i32);
                out.push((Reason::Claim { by: by.id, provinces }, points));
            }
        }
    }
    if s.people.max(t.people) > UNEQUAL * s.people.min(t.people) {
        out.push((Reason::Unequal { stronger: if s.people > t.people { s.id } else { t.id } }, -1));
    }
    let luck = luck(seed, [s, t].map(|s| s.moved_from.unwrap_or(s.id)));
    if luck != 0 {
        out.push((Reason::History, luck));
    }
    out
}

/// -2 to 2, the middle more often. By the first id each state had: a seat that moves a little
/// starts no war.
fn luck(seed: u64, ids: [StateId; 2]) -> i32 {
    let [p, q] = pair(ids[0], ids[1]);
    // Multiplied, or a seed and an id that are alike would cancel out.
    let mut z = seed.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ ((p.0 as u64) << 32 | q.0 as u64);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    (z % 3) as i32 + ((z >> 32) % 3) as i32 - 2
}

impl Alive {
    /// How this state stands with all it knows, the worst first.
    pub fn relations_of(&self, id: StateId) -> Vec<(StateId, &Relation)> {
        let mut out: Vec<_> = self.relations.iter().filter_map(|r| Some((r.with(id)?, r))).collect();
        out.sort_by_key(|(other, r)| (r.stance, *other));
        out
    }

    pub fn relation(&self, p: StateId, q: StateId) -> Option<&Relation> {
        let i = self.relations.binary_search_by_key(&pair(p, q), |r| r.states).ok()?;
        Some(&self.relations[i])
    }

    /// One reason in words, with its points: "same culture (+2)".
    pub fn reason_words(&self, reason: &(Reason, i32)) -> String {
        let name = |kind, id| self.name(kind, id).map_or("?", |n| n.text.as_str());
        let state = |id: StateId| name(Kind::State, id.0);
        let words = match &reason.0 {
            Reason::SameCulture => "same culture".into(),
            Reason::KinCulture => "related cultures".into(),
            Reason::SameReligion => "same religion".into(),
            Reason::OtherReligion => "rival religions".into(),
            Reason::SplitReligion => "one religion split from the other".into(),
            Reason::NaturalBorder => "a border of rivers and mountains".into(),
            Reason::OpenBorder { km } => format!("{} km of open border", (km / 10.0).round() * 10.0),
            Reason::Claim { by, provinces } => match provinces[..] {
                [one] => format!("{} claims {}", state(*by), name(Kind::Region, one)),
                _ => format!("{} claims {} provinces of its culture", state(*by), provinces.len()),
            },
            Reason::Unequal { stronger } => format!("{} is much stronger", state(*stronger)),
            Reason::History if reason.1 > 0 => "old friendship".into(),
            Reason::History => "old quarrels".into(),
            Reason::Overlord(id) => return format!("follows {} into war", state(*id)),
        };
        format!("{words} ({}{})", if reason.1 > 0 { "+" } else { "\u{2212}" }, reason.1.abs())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::{AliveEdits, set_names, settle_again, tests::peopled_world};

    #[test]
    fn relations_have_reasons() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let states = &a.realms.states;
        assert!(!a.relations.is_empty());
        assert!(a.relations.is_sorted_by(|p, q| p.states < q.states));
        let of = |id: StateId| states.iter().find(|s| s.id == id).unwrap();
        for r in &a.relations {
            let [p, q] = r.states.map(of);
            let lord = |s: &rg_realms::State| s.overlord.map(|o| states[o as usize].id);
            assert!(lord(p) != Some(q.id) && lord(q) != Some(p.id));
            if lord(p).is_none() && lord(q).is_none() {
                assert_eq!(r.stance, Stance::of(r.reasons.iter().map(|x| x.1).sum()));
            } else if r.stance == Stance::War {
                assert!(matches!(r.reasons[0].0, Reason::Overlord(_)), "a vassal began a war");
            }
            assert!(r.reasons.iter().all(|x| !a.reason_words(x).contains('?')));
            for (reason, _) in &r.reasons {
                if let Reason::Claim { by, provinces } = reason {
                    let holder = states.iter().position(|s| Some(s.id) == r.with(*by)).unwrap();
                    assert!(provinces.iter().all(|id| a.realms.provinces.iter().any(|v| v.id.0 == *id && v.state as usize == holder)));
                }
            }
        }
        // Whoever shares a border on land is on the list.
        for b in a.realms.state_borders.lines.iter().filter(|b| b.kind == BorderKind::Land && b.left != NOBODY && b.right != NOBODY && b.left != b.right) {
            let (p, q) = (&states[b.left as usize], &states[b.right as usize]);
            let bound = p.overlord == Some(b.right) || q.overlord == Some(b.left);
            assert_eq!(a.relation(p.id, q.id).is_none(), bound);
        }
    }

    #[test]
    fn a_stance_by_hand_changes_only_that_pair() {
        let mut w = peopled_world();
        let before = w.alive.clone().unwrap();
        let states = &before.realms.states;
        let free = |r: &&Relation| r.states.iter().all(|id| states.iter().enumerate().all(|(k, s)| s.id != *id || s.overlord.is_none() && states.iter().all(|t| t.overlord != Some(k as u16))));
        let old = before.relations.iter().filter(free).find(|r| r.stance != Stance::War).unwrap();
        let [p, q] = old.states;
        let mut edits = AliveEdits::default();
        assert!(edits.set_relation(&w, [p, p], Some(Stance::War)).is_err());
        assert!(edits.set_relation(&w, [p, StateId(1)], Some(Stance::War)).is_err());
        // Either order is the same pair, and the last word counts.
        edits.set_relation(&w, [p, q], Some(Stance::Allied)).unwrap();
        edits.set_relation(&w, [q, p], Some(Stance::War)).unwrap();
        assert_eq!(edits.relations.len(), 1);
        set_names(&mut w, &edits);
        w.params.alive.edits = edits.clone();
        let a = w.alive.as_ref().unwrap();
        let new = a.relation(q, p).unwrap();
        assert!(new.by_hand && new.stance == Stance::War && new.reasons == old.reasons);
        assert!(a.names == before.names && a.routes == before.routes);
        let others = |a: &Alive| a.relations.iter().filter(|r| r.states != old.states).cloned().collect::<Vec<_>>();
        assert!(others(a) == others(&before));
        // The same from the whole way round, and from the file.
        assert!(settle_again(&w, &w.params.alive, &|_| true).unwrap().relations == a.relations);
        let back = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
        assert!(back.alive.unwrap().relations == a.relations && back.params.alive.edits.relations == edits.relations);
        // Taken back.
        edits.set_relation(&w, [p, q], None).unwrap();
        assert!(edits.relations.is_empty());
        set_names(&mut w, &edits);
        assert!(w.alive.unwrap().relations == before.relations);
    }

    #[test]
    fn vassals_follow_their_overlord_into_war() {
        let w = peopled_world();
        let mut a = w.alive.clone().unwrap();
        // Two neighbours, one of them the vassal of a third that is at war with the other.
        a.realms.states.iter_mut().for_each(|s| s.overlord = None);
        let r = relations(&a, 1, 6.371e6, &[]);
        let at = |id: StateId| a.realms.states.iter().position(|s| s.id == id).unwrap();
        let [p, q] = r[0].states.map(at);
        let lord = (0..a.realms.states.len()).find(|&k| k != p && k != q).unwrap();
        a.realms.states[p].overlord = Some(lord as u16);
        let id = |k: usize| a.realms.states[k].id;
        let stances = |stance| relations(&a, 1, 6.371e6, &[(pair(id(lord), id(q)), stance)]);
        let find = |r: &[Relation]| r.iter().find(|r| r.states == pair(id(p), id(q))).cloned().unwrap();
        let war = find(&stances(Stance::War));
        assert!(war.stance == Stance::War && war.reasons[0] == (Reason::Overlord(id(lord)), 0) && !war.by_hand);
        assert!(find(&stances(Stance::Allied)).stance > Stance::War);
        // It isn't at war with its own overlord, even when asked to be.
        assert!(!relations(&a, 1, 6.371e6, &[(pair(id(lord), id(p)), Stance::War)]).iter().any(|r| r.states == pair(id(p), id(lord))));
    }

    #[test]
    fn luck_is_even() {
        let mut count = [0; 5];
        (0..9000).for_each(|k| count[(luck(k, [StateId(5 + k as u32), StateId(77)]) + 2) as usize] += 1);
        assert_eq!(luck(3, [StateId(5), StateId(9)]), luck(3, [StateId(9), StateId(5)]));
        for (n, want) in count.into_iter().zip([1000i32, 2000, 3000, 2000, 1000]) {
            assert!((n - want).abs() < 200, "{count:?}");
        }
    }
}
