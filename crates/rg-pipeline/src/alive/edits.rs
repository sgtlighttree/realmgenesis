//! What the user changed by hand: names, notes, how a culture's language sounds, borders, states,
//! towns and roads (alive-world.md §6).
//!
//! An edit belongs to a world seed and to a place: ids are cells of the society grid. When the
//! terrain or the settings change, it goes to the nearest thing of its kind; with none close by
//! it waits, and takes effect again when its place comes back. Edits are never thrown away.
//!
//! Names, notes, sounds and landmarks change a finished world at once ([`set_names`]). The others need the people to
//! be settled again: change `AliveEdits` with its methods, then call `settle_again`.

use super::landmarks::{self, Landmark, LandmarkKind};
use super::relations::{Stance, pair};
use super::armies::{ArmyOf, ByHand, MOST};
use rg_arms::Arms;
use super::religion::{self, ReligionId};
use super::{Alive, Before, Named, Tongue, book_of, find_cultures, give_names, has_own_name, landmark_rows, society_grid, tongues_of};
use crate::World;
use glam::DVec3;
use rg_terrain::{is_land, lake_share};
use rg_geo::CubeField;
use rg_names::{Kind, Name, Preset};
use rg_routes::travel::{By, Leg, Travel};
use rg_routes::{RoadClass, RoadEdit, RoadEnd};
use rg_scenery::town::Style;
use rg_realms::{Claim, Culture, CultureId, Edits, Paint, ProvinceId, Shape, StateId, To};
use rg_settle::{HandTown, SOCIETY_RES, Settlement, SettlementId, Society, TOWN_REACH_KM, places};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// How far an edit looks for its place, km.
const HEARTH_REACH_KM: f64 = 300.0;
const LANDMARK_REACH_KM: f64 = 100.0;
const LONGEST: usize = 40;
/// Kinds whose id is a town: the town itself, what it rules, and the religion that began there.
const SEATS: [Kind; 4] = [Kind::Settlement, Kind::State, Kind::Region, Kind::Religion];

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AliveEdits {
    pub names: Vec<HandName>,
    pub sounds: Vec<HandSound>,
    /// In the order they were drawn: a later one lies on top.
    pub borders: Vec<HandBorder>,
    pub states: Vec<HandState>,
    pub towns: Vec<TownEdit>,
    pub landmarks: Vec<HandLandmark>,
    pub religions: Vec<HandReligion>,
    /// Those of landmarks are in `landmarks`.
    pub notes: Vec<HandNote>,
    /// In the order they were made: a road can be built where one was taken away.
    pub roads: Vec<HandRoad>,
    /// Each pair of states at most once.
    pub relations: Vec<HandRelation>,
    /// At most one for each state.
    pub arms: Vec<HandArms>,
    /// At most one for each army.
    pub armies: Vec<HandArmy>,
    /// At most one for each town, and one for each state.
    pub buildings: Vec<HandBuildings>,
}

impl HandArmy {
    fn states(&self) -> impl Iterator<Item = StateId> {
        let enemy = if let ArmyOf::Against(e) = self.of { Some(e) } else { None };
        std::iter::once(self.state).chain(enemy)
    }

    /// Let it speak of the towns that are the seats now.
    fn now(&mut self, id: impl Fn(u32) -> u32) {
        self.state = StateId(id(self.state.0));
        if let ArmyOf::Against(e) = &mut self.of {
            *e = StateId(id(e.0));
        }
    }
}

/// An army the user raised, moved or changed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandArmy {
    pub seed: u64,
    pub state: StateId,
    pub of: ArmyOf,
    /// `None`: where it stands by itself.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub at: Option<DVec3>,
    /// `None`: as many as it has by itself. 0: it is gone.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub men: Option<u32>,
}

/// The coat of arms the user gave a state.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandArms {
    pub seed: u64,
    pub state: StateId,
    pub arms: Arms,
    /// Drawn for the state ("New arms"), not made by the user: a vassal's get its overlord's sign
    /// on top, whoever that is.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub drawn: bool,
}

/// How the houses look in 3D, chosen by the user.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandBuildings {
    pub seed: u64,
    /// `SettlementId`.
    pub town: u32,
    /// All towns and villages of the state that this town rules, but for those with a choice of their own.
    pub state: bool,
    pub style: Style,
    /// In a tree city: how many live in giant trees, 0 to 1. The others have houses on the ground.
    #[serde(default = "rg_scenery::town::usual_trees")]
    pub trees: f64,
}

/// How two states stand, because the user says so.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandRelation {
    pub seed: u64,
    pub states: [StateId; 2],
    pub stance: Stance,
}

/// What the user wrote about a town, state, river…
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandNote {
    pub seed: u64,
    /// `Kind` as a word.
    pub kind: String,
    pub id: u64,
    pub text: String,
}

/// A road built or taken away. Its towns are `SettlementId`s.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandRoad {
    pub seed: u64,
    pub what: RoadEdit,
}

/// A landmark put there, taken away or written about by hand.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandLandmark {
    pub seed: u64,
    pub kind: LandmarkKind,
    /// As in `Landmark`.
    pub cell: u32,
    pub at: DVec3,
    /// It exists only because of this edit. Otherwise the generator made it.
    pub added: bool,
    pub gone: bool,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
}

/// Land painted or claimed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandBorder {
    pub seed: u64,
    pub what: BorderEdit,
    pub area: Shape,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum BorderEdit {
    State(To<StateId>),
    Culture(To<CultureId>),
    /// Weaker than paint. Where claims overlap, the closest town of a claimant decides.
    Claim(StateId),
    /// Inside a state. A dab of a province on its own seat founds it; one of `Nobody` ends the
    /// province that is ruled from there.
    Province(To<ProvinceId>),
    /// What people believe there. `Nobody`: the old ways of their culture.
    Religion(To<ReligionId>),
}

/// A religion that begins in this town, or doesn't, because the user says so.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandReligion {
    pub seed: u64,
    /// `SettlementId`.
    pub town: u32,
    pub exists: bool,
}

/// A state that exists, or doesn't, because the user says so. The id is its seat.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandState {
    pub seed: u64,
    pub id: StateId,
    pub exists: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TownEdit {
    pub seed: u64,
    #[serde(flatten)]
    pub town: HandTown,
    /// For a town put there by hand and moved since: the id it began with.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first: Option<SettlementId>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandName {
    /// The world it was given in.
    pub seed: u64,
    /// `Kind` as a word.
    pub kind: String,
    pub id: u64,
    pub text: String,
    pub ascii: String,
    /// Empty for a typed name.
    pub say: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gloss: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HandSound {
    pub seed: u64,
    /// `CultureId`.
    pub culture: u32,
    /// `Preset::name()`.
    pub preset: String,
}

impl AliveEdits {
    /// (index of the edit, id of the thing it names) for one kind; `None` = waiting.
    fn names_of(&self, seed: u64, kind: Kind, names: &[Named], radius_m: f64) -> Vec<(usize, Option<u64>)> {
        self.find(seed, kind, self.names.iter().map(|n| (n.seed, n.kind.as_str(), n.id)), names, radius_m)
    }

    /// The same for the notes.
    fn notes_of(&self, seed: u64, kind: Kind, names: &[Named], radius_m: f64) -> Vec<(usize, Option<u64>)> {
        self.find(seed, kind, self.notes.iter().map(|n| (n.seed, n.kind.as_str(), n.id)), names, radius_m)
    }

    /// Which things of one kind the user spoke of. `said`: seed, kind and id in every edit.
    fn find<'a>(&self, seed: u64, kind: Kind, said: impl Iterator<Item = (u64, &'a str, u64)>, names: &[Named], radius_m: f64) -> Vec<(usize, Option<u64>)> {
        let word = format!("{kind:?}");
        // The name of a town or landmark that the user took away goes with it, not to one nearby.
        let gone = |id: u64| match kind {
            Kind::Landmark => self.landmarks_of(seed).iter().any(|e| !e.added && e.gone && landmarks::key(e.kind, e.cell, false) as u64 == id),
            _ => SEATS.contains(&kind) && self.removed(seed, id),
        };
        let (mine, ids): (Vec<usize>, Vec<u64>) = said.enumerate().filter(|(_, e)| e.0 == seed && e.1 == word && !gone(e.2)).map(|(i, e)| (i, e.2)).unzip();
        if mine.is_empty() {
            return Vec::new();
        }
        let things: Vec<u64> = names.iter().filter(|n| n.kind == kind).map(|n| n.id).collect();
        if kind == Kind::Landmark {
            return mine.into_iter().zip(landmark_places(&ids, &things, LANDMARK_REACH_KM * 1000.0 / radius_m)).collect();
        }
        if kind == Kind::Religion {
            return mine.into_iter().zip(religion_places(&ids, &things, radius_m)).collect();
        }
        let reach_km = match kind {
            Kind::People => HEARTH_REACH_KM,
            Kind::Sea => 400.0,
            Kind::Mountain => 300.0,
            Kind::River => 200.0,
            Kind::Lake | Kind::Fjord => 100.0,
            _ => TOWN_REACH_KM,
        };
        let reach = reach_km * 1000.0 / radius_m;
        mine.into_iter().zip(places(&ids, &things, reach)).collect()
    }

    /// (index of the edit, culture it is for).
    pub(super) fn sounds_of(&self, seed: u64, cultures: &[rg_realms::Culture], radius_m: f64) -> Vec<(usize, u32)> {
        let mine: Vec<usize> = (0..self.sounds.len()).filter(|&i| self.sounds[i].seed == seed).collect();
        let ids: Vec<u64> = mine.iter().map(|&i| self.sounds[i].culture as u64).collect();
        let things: Vec<u64> = cultures.iter().map(|c| c.id.0 as u64).collect();
        let placed = places(&ids, &things, HEARTH_REACH_KM * 1000.0 / radius_m);
        mine.into_iter().zip(placed).filter_map(|(i, p)| Some((i, p? as u32))).collect()
    }

    /// Names of this world that have a place now: (index of the edit, the thing).
    pub(super) fn placed(&self, seed: u64, names: &[Named], radius_m: f64) -> Vec<(usize, (Kind, u64))> {
        let of = |kind| self.names_of(seed, kind, names, radius_m).into_iter().filter_map(move |(i, id)| Some((i, (kind, id?))));
        Kind::ALL.into_iter().flat_map(of).collect()
    }

    /// Sounds set by hand: (culture, preset).
    pub(super) fn presets(&self, seed: u64, cultures: &[rg_realms::Culture], radius_m: f64) -> Vec<(u32, Preset)> {
        let sounds = self.sounds_of(seed, cultures, radius_m).into_iter();
        sounds.filter_map(|(i, c)| Some((c, preset(&self.sounds[i].preset)?))).collect()
    }

    /// The edits of this world whose place is gone.
    pub fn waiting<'a>(&'a self, w: &'a World) -> Waiting<'a> {
        let Some(a) = &w.alive else { return Waiting::default() };
        let (seed, radius_m) = (w.params.tectonics.seed, w.params.tectonics.radius_m);
        let names = Kind::ALL.into_iter().flat_map(|k| self.names_of(seed, k, &a.names, radius_m));
        let notes = Kind::ALL.into_iter().flat_map(|k| self.notes_of(seed, k, &a.names, radius_m));
        let there = |id: SettlementId| a.society.settlements.iter().any(|t| t.id == id);
        let now = self.owners_now(seed, &a.society, radius_m);
        let known = |id: u32| now.iter().any(|n| n.0 == id && n.1.is_some());
        let old = self.old_beliefs_now(seed, &a.realms.cultures, radius_m);
        let is_lost = |what: BorderEdit| match what {
            BorderEdit::Religion(To::Owner(id)) if id.people().is_some() => old.contains(&(id, None)),
            _ => what.seat().is_some_and(|id| !known(id)),
        };
        let states = self.states.iter().filter(|s| s.seed == seed && s.exists).map(|s| s.id.0);
        let founded = states.chain(self.religions.iter().filter(|r| r.seed == seed && r.exists).map(|r| r.town));
        Waiting {
            names: names.filter(|(_, id)| id.is_none()).map(|(i, _)| &self.names[i]).collect(),
            notes: notes.filter(|(_, id)| id.is_none()).map(|(i, _)| &self.notes[i]).collect(),
            roads: self.roads_waiting(seed, a, radius_m),
            relations: self.relations_now(seed, a, radius_m).iter().filter(|(r, now)| now.is_none_or(|[p, q]| a.relation(p, q).is_none()) && !r.states.iter().any(|s| self.is_ended(seed, *s))).count(),
            arms: self.arms_now(seed, a, radius_m).iter().filter(|(h, now)| now.is_none() && !self.is_ended(seed, h.state)).count(),
            armies: self.armies_now(seed, a, radius_m).iter().filter(|(h, now)| h.men != Some(0) && !self.is_ended(seed, h.state) && now.is_none_or(|(state, of)| a.army(state).is_none_or(|s| s.field.iter().all(|f| f.of != of)))).count(),
            towns: self.towns_of(seed).iter().filter(|t| t.at.is_some() && !there(t.id)).count(),
            landmarks: landmarks::waiting(&a.landmarks, &self.landmarks_of(seed), LANDMARK_REACH_KM * 1000.0 / radius_m),
            borders: self.borders.iter().filter(|b| b.seed == seed && is_lost(b.what)).count(),
            // Where the user took the town away, nothing waits.
            founded: founded.filter(|&id| !known(id) && !self.removed(seed, id as u64)).count(),
        }
    }

    fn landmarks_of(&self, seed: u64) -> Vec<&HandLandmark> {
        // Only a damaged file has one that stands nowhere.
        self.landmarks.iter().filter(|l| l.seed == seed && SettlementId::is_cell(l.cell as u64) && is_somewhere(l.at)).collect()
    }

    /// The generated landmarks in `found` with the edits of this world on them.
    pub(super) fn on_landmarks(&self, seed: u64, found: &[Landmark], radius_m: f64) -> Vec<Landmark> {
        landmarks::with_edits(found, &self.landmarks_of(seed), LANDMARK_REACH_KM * 1000.0 / radius_m)
    }

    /// Put a landmark there. Returns its key. It changes the world with [`set_names`], as do the
    /// next three.
    pub fn add_landmark(&mut self, w: &World, kind: LandmarkKind, at: DVec3) -> Result<u32, String> {
        self.put_landmark(w, kind, at, None)
    }

    fn put_landmark(&mut self, w: &World, kind: LandmarkKind, at: DVec3, moving: Option<u32>) -> Result<u32, String> {
        let a = w.alive.as_ref().filter(|a| !a.realms.cultures.is_empty()).ok_or("Nobody lives here.")?;
        let seed = w.params.tectonics.seed;
        let cell = SettlementId::at(&society_grid(), at).0;
        if a.sights().any(|l| (l.kind, l.cell) == (kind, cell) && Some(l.key()) != moving) {
            return Err(format!("There is a {} right beside it already.", kind.word().to_lowercase()));
        }
        self.landmarks.push(HandLandmark { seed, kind, cell, at, added: true, gone: false, note: String::new() });
        Ok(landmarks::key(kind, cell, true))
    }

    /// It keeps its name and note, and counts as placed by hand from then on.
    pub fn move_landmark(&mut self, w: &World, key: u32, to: DVec3) -> Result<u32, String> {
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        let l = a.landmark(key).ok_or("That landmark isn't there any more.")?;
        let seed = w.params.tectonics.seed;
        self.remove_landmark(w, key); // also writes down whose name is whose
        let new = self.put_landmark(w, l.kind, to, Some(key))?;
        self.landmarks.last_mut().expect("just added").note = l.note.clone();
        let word = format!("{:?}", Kind::Landmark);
        self.names.retain(|n| n.seed != seed || n.kind != word || n.id != key as u64);
        self.names.extend(a.name(Kind::Landmark, key).map(|n| HandName::new(seed, Kind::Landmark, new, n.clone())));
        Ok(new)
    }

    pub fn remove_landmark(&mut self, w: &World, key: u32) {
        let Some(l) = w.alive.as_ref().and_then(|a| a.landmark(key)) else { return };
        self.settle_landmarks(w);
        let seed = w.params.tectonics.seed;
        if l.by_hand {
            self.landmarks.retain(|e| !(e.added && (e.seed, e.kind, e.cell) == (seed, l.kind, l.cell)));
            let word = format!("{:?}", Kind::Landmark);
            self.names.retain(|n| n.seed != seed || n.kind != word || n.id != key as u64);
        } else {
            self.landmark_edit(seed, l).gone = true;
        }
    }

    /// Write about a thing. An empty text takes the note away.
    pub fn write_note(&mut self, w: &World, kind: Kind, id: u32, text: &str) {
        if kind == Kind::Landmark {
            return self.write_landmark_note(w, id, text);
        }
        let Some(a) = w.alive.as_ref().filter(|a| a.name(kind, id).is_some()) else { return };
        let (seed, text) = (w.params.tectonics.seed, text.trim().to_string());
        let old = self.notes_of(seed, kind, &a.names, w.params.tectonics.radius_m).into_iter().find(|n| n.1 == Some(id as u64));
        match (old, text.is_empty()) {
            (Some((i, _)), true) => _ = self.notes.remove(i),
            (Some((i, _)), false) => self.notes[i].text = text,
            (None, true) => {}
            (None, false) => self.notes.push(HandNote { seed, kind: format!("{kind:?}"), id: id as u64, text }),
        }
    }

    fn write_landmark_note(&mut self, w: &World, key: u32, note: &str) {
        let Some(l) = w.alive.as_ref().and_then(|a| a.landmark(key)) else { return };
        self.settle_landmarks(w);
        self.landmark_edit(w.params.tectonics.seed, l).note = note.trim().to_string();
        self.landmarks.retain(|e| e.added || e.gone || !e.note.is_empty());
    }

    /// After a change of the terrain an edit can be for a landmark in the next cell. Before one is
    /// changed, write down which they are for now.
    fn settle_landmarks(&mut self, w: &World) {
        let Some(a) = &w.alive else { return };
        let (seed, radius_m) = (w.params.tectonics.seed, w.params.tectonics.radius_m);
        for (i, id) in self.names_of(seed, Kind::Landmark, &a.names, radius_m) {
            self.names[i].id = id.unwrap_or(self.names[i].id);
        }
        let mine: Vec<HandLandmark> = self.landmarks_of(seed).into_iter().cloned().collect();
        let targets = landmarks::targets(&a.landmarks, &mine.iter().collect::<Vec<_>>(), LANDMARK_REACH_KM * 1000.0 / radius_m);
        for (old, now) in mine.iter().zip(targets) {
            if let (Some(l), Some(e)) = (now.map(|i| &a.landmarks[i]), self.landmarks.iter_mut().find(|e| *e == old)) {
                (e.cell, e.at) = (l.cell, l.at);
            }
        }
    }

    /// The edit of this landmark, made if there is none.
    fn landmark_edit(&mut self, seed: u64, l: &Landmark) -> &mut HandLandmark {
        let mine = |e: &HandLandmark| (e.seed, e.kind, e.cell, e.added) == (seed, l.kind, l.cell, l.by_hand);
        let i = self.landmarks.iter().position(mine).unwrap_or_else(|| {
            self.landmarks.push(HandLandmark { seed, kind: l.kind, cell: l.cell, at: l.at, added: false, gone: false, note: String::new() });
            self.landmarks.len() - 1
        });
        &mut self.landmarks[i]
    }

    /// The roads by hand, for the towns there are now.
    pub(super) fn of_roads(&self, seed: u64, society: &Society, radius_m: f64) -> Vec<RoadEdit> {
        let owners = self.owners_now(seed, society, radius_m);
        let town = |id: u32| owners.iter().find(|o| o.0 == id).and_then(|o| o.1);
        let now = |e: &RoadEdit| match e {
            RoadEdit::Build { from, to, class } => Some(RoadEdit::Build { from: town(*from)?, to: town(*to)?, class: *class }),
            RoadEdit::Remove { at, ends } => {
                let end = |e: RoadEnd| Some(if let RoadEnd::Town(id) = e { RoadEnd::Town(town(id)?) } else { e });
                Some(RoadEdit::Remove { at: *at, ends: [end(ends[0])?, end(ends[1])?] })
            }
        };
        self.roads.iter().filter(|r| r.seed == seed).filter_map(|r| now(&r.what)).collect()
    }

    fn roads_waiting(&self, seed: u64, a: &Alive, radius_m: f64) -> Vec<&HandRoad> {
        let built: Vec<&HandRoad> = self.roads.iter().filter(|r| r.seed == seed && matches!(r.what, RoadEdit::Build { .. })).collect();
        if built.is_empty() {
            return built;
        }
        let owners = self.owners_now(seed, &a.society, radius_m);
        let networks = Travel::networks(&a.routes);
        let network = |id: u32| {
            let id = owners.iter().find(|o| o.0 == id)?.1;
            a.routes.knots.iter().position(|k| k.town == id).filter(|_| id.is_some()).map(|k| networks[k])
        };
        let place = |id: u32| SettlementId(id).cell_centre();
        // Taken away again since, all of it or a stretch on its way.
        let undone = |r: &HandRoad, from: u32, to: u32| {
            let (p, q) = (place(from), place(to));
            let on_the_way = |at: DVec3| p.angle_between(at) + at.angle_between(q) < 1.5 * p.angle_between(q);
            let later = self.roads.iter().rev().take_while(|l| *l != r).filter(|l| l.seed == seed);
            later.into_iter().any(|l| matches!(l.what, RoadEdit::Remove { at, .. } if on_the_way(at)))
        };
        let is_lost = |r: &&HandRoad| match r.what {
            // Where the user took the town away, nothing waits.
            RoadEdit::Build { from, to, .. } if !self.removed(seed, from as u64) && !self.removed(seed, to as u64) => (network(from).is_none() || network(from) != network(to)) && !undone(r, from, to),
            _ => false,
        };
        built.into_iter().filter(is_lost).collect()
    }

    /// Build a road between two towns. The error is a sentence for the user.
    pub fn build_road(&mut self, w: &World, from: u32, to: u32, class: RoadClass) -> Result<(), String> {
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        let name = |id: u32| a.name(Kind::Settlement, id).map(|n| n.text.as_str()).ok_or("That town isn't there any more.");
        let (p, q) = (name(from)?, name(to)?);
        if from == to {
            return Err("A road needs two towns.".into());
        }
        let travel = Travel::new(&a.routes);
        let way = travel.from_town(from, By::Land, |t, _| t == to).pop().filter(|j| j.to == to);
        let is_direct = |j: &rg_routes::travel::Journey| {
            let good = |l: &Leg| matches!(l, Leg::Road(k, _) if travel.road(*k).class >= class);
            let towns = j.legs.iter().filter_map(|l| if let Leg::Road(k, _) = l { Some(travel.road(*k).ends) } else { None }).flatten().filter_map(|e| a.routes.knots[e as usize].town);
            j.legs.iter().all(good) && towns.into_iter().all(|t| t == from || t == to)
        };
        // Unless it was taken away and the world hasn't caught up with that yet.
        let seed = w.params.tectonics.seed;
        if way.as_ref().is_some_and(is_direct) && self.roads == w.params.alive.edits.roads {
            return Err(format!("There is such a road between {p} and {q} already."));
        }
        self.settle_ids(w);
        let what = RoadEdit::Build { from: from.min(to), to: from.max(to), class };
        // Unless something was taken away since: then it is built again.
        let there = self.roads.iter().rposition(|r| r.seed == seed && r.what == what);
        if there.is_some_and(|i| self.roads[i..].iter().all(|r| r.seed != seed || matches!(r.what, RoadEdit::Build { .. }))) {
            return Err(format!("You have built that road between {p} and {q} already. It goes the easiest way."));
        }
        self.roads.retain(|r| r.seed != seed || r.what != what);
        self.roads.push(HandRoad { seed, what });
        Ok(())
    }

    /// Take a road away (index into `Routes::roads`), up to the next town or fork on both sides.
    pub fn remove_road(&mut self, w: &World, road: usize) -> Result<(), String> {
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        let r = a.routes.roads.get(road).ok_or("That road isn't there any more.")?;
        self.settle_ids(w);
        let ends = r.ends.map(|e| {
            let knot = &a.routes.knots[e as usize];
            knot.town.map_or(RoadEnd::Fork(knot.at), RoadEnd::Town)
        });
        let what = RoadEdit::Remove { at: r.line[r.line.len() / 2], ends };
        let seed = w.params.tectonics.seed;
        if self.roads.last().is_none_or(|last| last.seed != seed || last.what != what) {
            self.roads.push(HandRoad { seed, what });
        }
        Ok(())
    }

    /// The state each of these ids means now; `None` when it is gone.
    fn states_now(&self, seed: u64, a: &Alive, radius_m: f64) -> impl Fn(StateId) -> Option<StateId> {
        let owners = self.owners_now(seed, &a.society, radius_m);
        let there: BTreeSet<StateId> = a.realms.states.iter().map(|s| s.id).collect();
        move |id| Some(StateId(owners.iter().find(|o| o.0 == id.0)?.1?)).filter(|now| there.contains(now))
    }

    /// The relations by hand, for the states there are now: `None` for a state that is gone.
    fn relations_now(&self, seed: u64, a: &Alive, radius_m: f64) -> Vec<(&HandRelation, Option<[StateId; 2]>)> {
        if self.relations.is_empty() {
            return Vec::new();
        }
        let state = self.states_now(seed, a, radius_m);
        let both = |r: &HandRelation| Some(pair(state(r.states[0])?, state(r.states[1])?));
        self.relations.iter().filter(|r| r.seed == seed).map(|r| (r, both(r))).collect()
    }

    /// The same for arms.
    fn arms_now(&self, seed: u64, a: &Alive, radius_m: f64) -> Vec<(&HandArms, Option<StateId>)> {
        if self.arms.is_empty() {
            return Vec::new();
        }
        let state = self.states_now(seed, a, radius_m);
        self.arms.iter().filter(|h| h.seed == seed).map(|h| (h, state(h.state))).collect()
    }

    /// Whose armies they are now, and which.
    fn armies_now(&self, seed: u64, a: &Alive, radius_m: f64) -> Vec<(&HandArmy, Option<(StateId, ArmyOf)>)> {
        if self.armies.is_empty() {
            return Vec::new();
        }
        let state = self.states_now(seed, a, radius_m);
        let of = |of: ArmyOf| if let ArmyOf::Against(s) = of { state(s).map(ArmyOf::Against) } else { Some(of) };
        self.armies.iter().filter(|h| h.seed == seed).map(|h| (h, state(h.state).zip(of(h.of)))).collect()
    }

    pub(super) fn of_armies(&self, seed: u64, a: &Alive, radius_m: f64) -> Vec<ByHand> {
        self.armies_now(seed, a, radius_m).into_iter().filter_map(|(h, now)| now.map(|(state, of)| ByHand { state, of, at: h.at.filter(|d| is_somewhere(*d)), men: h.men.map(|m| m.min(MOST)) })).collect()
    }

    /// Raise a new army of this state. Returns which one it is. It changes the world with [`set_names`].
    pub fn add_army(&mut self, w: &World, state: StateId, at: DVec3, men: u32) -> Result<ArmyOf, String> {
        let seed = w.params.tectonics.seed;
        w.alive.as_ref().and_then(|a| a.army(state)).ok_or("That state isn't there any more.")?;
        self.settle_ids(w);
        let is_free = |n: &u32| self.armies.iter().all(|h| h.of != ArmyOf::New(*n));
        let of = ArmyOf::New((1..).find(is_free).expect("fewer armies than numbers"));
        self.armies.push(HandArmy { seed, state, of, at: Some(at), men: Some(men) });
        Ok(of)
    }

    /// Move an army, or give it another size (0: it is gone); what is `None` stays.
    pub fn change_army(&mut self, w: &World, state: StateId, of: ArmyOf, at: Option<DVec3>, men: Option<u32>) -> Result<(), String> {
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        // It can have gone while the tool was in hand.
        if a.army(state).is_none_or(|s| s.field.iter().all(|f| f.of != of)) {
            return Err("That army isn't there any more.".into());
        }
        self.settle_ids(w);
        let seed = w.params.tectonics.seed;
        let i = self.armies.iter().position(|h| (h.seed, h.state, h.of) == (seed, state, of)).unwrap_or_else(|| {
            self.armies.push(HandArmy { seed, state, of, at: None, men: None });
            self.armies.len() - 1
        });
        let h = &mut self.armies[i];
        (h.at, h.men) = (at.or(h.at), men.or(h.men));
        if matches!(of, ArmyOf::New(_)) && h.men == Some(0) {
            self.armies.remove(i);
        }
        Ok(())
    }

    /// Has the user changed armies of this state, also by taking one away?
    pub fn has_armies(&self, w: &World, state: StateId) -> bool {
        let (Some(a), t) = (&w.alive, &w.params.tectonics) else { return false };
        self.armies_now(t.seed, a, t.radius_m).iter().any(|(h, now)| now.is_some_and(|n| n.0 == state) || h.state == state)
    }

    /// All armies of this state as they are without the user.
    pub fn reset_armies(&mut self, w: &World, state: StateId) {
        self.settle_ids(w);
        let seed = w.params.tectonics.seed;
        self.armies.retain(|h| h.seed != seed || h.state != state);
    }

    pub(super) fn of_arms(&self, seed: u64, a: &Alive, radius_m: f64) -> Vec<(StateId, Arms, bool)> {
        self.arms_now(seed, a, radius_m).into_iter().filter_map(|(h, now)| Some((now?, h.arms, h.drawn))).collect()
    }

    /// Give a state these arms; `None`: those it has by itself. `drawn`: see [`HandArms`]. It changes the world with [`set_names`].
    pub fn set_arms(&mut self, w: &World, state: StateId, arms: Option<Arms>, drawn: bool) -> Result<(), String> {
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        if a.arms(state).is_none() {
            return Err("That state isn't there any more.".into());
        }
        self.settle_ids(w);
        let seed = w.params.tectonics.seed;
        self.arms.retain(|h| h.seed != seed || h.state != state);
        self.arms.extend(arms.map(|arms| HandArms { seed, state, arms, drawn }));
        Ok(())
    }

    /// The ways of building chosen by hand, for the towns there are now.
    pub fn buildings_now(&self, seed: u64, society: &Society, radius_m: f64) -> Vec<HandBuildings> {
        if self.buildings.iter().all(|h| h.seed != seed) {
            return Vec::new();
        }
        let owners = self.owners_now(seed, society, radius_m);
        let now = |id: u32| owners.iter().find(|o| o.0 == id).and_then(|o| o.1);
        self.buildings.iter().filter(|h| h.seed == seed).filter_map(|h| Some(HandBuildings { town: now(h.town)?, ..*h })).collect()
    }

    /// Let a town, or the whole state it rules, build like this (the style, and how many live in trees);
    /// `None`: as its people would. It changes the
    /// world with [`set_names`].
    pub fn set_buildings(&mut self, w: &World, town: u32, state: bool, look: Option<(Style, f64)>) -> Result<(), String> {
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        let there = if state { a.realms.states.iter().any(|s| s.id.0 == town) } else { a.society.settlements.iter().any(|t| t.id.0 == town) };
        if !there {
            return Err("That place isn't there any more.".into());
        }
        self.settle_ids(w);
        let seed = w.params.tectonics.seed;
        self.buildings.retain(|h| (h.seed, h.town, h.state) != (seed, town, state));
        self.buildings.extend(look.map(|(style, trees)| HandBuildings { seed, town, state, style, trees: trees.clamp(0.0, 1.0) }));
        Ok(())
    }

    pub(super) fn of_relations(&self, seed: u64, a: &Alive, radius_m: f64) -> Vec<([StateId; 2], Stance)> {
        self.relations_now(seed, a, radius_m).into_iter().filter_map(|(r, now)| Some((now?, r.stance))).collect()
    }

    /// Let two states stand like this; `None`: as it is worked out. It changes the world with [`set_names`].
    pub fn set_relation(&mut self, w: &World, states: [StateId; 2], stance: Option<Stance>) -> Result<(), String> {
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        let of = |id: StateId| a.realms.states.iter().find(|s| s.id == id).ok_or("That state isn't there any more.");
        let (p, q) = (of(states[0])?, of(states[1])?);
        let lord = |s: &rg_realms::State| s.overlord.map(|o| a.realms.states[o as usize].id);
        if p.id == q.id {
            return Err("That takes two states.".into());
        }
        if stance.is_some() && (lord(p) == Some(q.id) || lord(q) == Some(p.id)) {
            return Err("One of them is the vassal of the other.".into());
        }
        self.settle_ids(w);
        let (seed, states) = (w.params.tectonics.seed, pair(p.id, q.id));
        self.relations.retain(|r| r.seed != seed || r.states != states);
        self.relations.extend(stance.map(|stance| HandRelation { seed, states, stance }));
        Ok(())
    }

    /// The towns by hand in this world.
    pub(super) fn towns_of(&self, seed: u64) -> Vec<HandTown> {
        self.towns.iter().filter(|t| t.seed == seed).map(|t| t.town).collect()
    }

    /// Every state and province the edits speak of, by the town that is its seat, and which town
    /// that is now: it may have shifted a little.
    fn owners_now(&self, seed: u64, society: &Society, radius_m: f64) -> Vec<(u32, Option<u32>)> {
        let painted = self.borders.iter().filter(|b| b.seed == seed).filter_map(|b| b.what.seat());
        let ids = painted.chain(self.states.iter().filter(|s| s.seed == seed).map(|s| s.id.0));
        let ids = ids.chain(self.religions.iter().filter(|r| r.seed == seed).map(|r| r.town));
        let ids = ids.chain(self.relations.iter().filter(|r| r.seed == seed).flat_map(|r| r.states.map(|s| s.0)));
        let ids = ids.chain(self.arms.iter().filter(|h| h.seed == seed).map(|h| h.state.0));
        let ids = ids.chain(self.armies.iter().filter(|h| h.seed == seed).flat_map(|h| h.states().map(|s| s.0)));
        let ids = ids.chain(self.buildings.iter().filter(|h| h.seed == seed).map(|h| h.town));
        let mut ids: Vec<u32> = ids.chain(self.roads.iter().filter(|r| r.seed == seed).flat_map(|r| r.towns())).collect();
        // A state whose seat the user took away is gone; no town nearby takes over its paint.
        ids.retain(|&id| !self.removed(seed, id as u64));
        ids.sort_unstable();
        ids.dedup();
        let wanted: Vec<u64> = ids.iter().map(|&s| s as u64).collect();
        let towns: Vec<u64> = society.settlements.iter().map(|t| t.id.0 as u64).collect();
        let now = places(&wanted, &towns, TOWN_REACH_KM * 1000.0 / radius_m);
        ids.into_iter().zip(now.into_iter().map(|n| n.map(|id| id as u32))).collect()
    }

    /// The edits of borders and states as the simulation wants them, for the towns there are now.
    /// Leaves out what has no place.
    pub(super) fn of_realms(&self, seed: u64, society: &Society, radius_m: f64, height_m: &CubeField<f32>) -> Edits {
        let owners = self.owners_now(seed, society, radius_m);
        let town = |id: u32| owners.iter().find(|o| o.0 == id).and_then(|o| o.1);
        let now = |id: StateId| town(id.0).map(StateId);
        let mut out = Edits::default();
        for s in self.states.iter().filter(|s| s.seed == seed) {
            let list = if s.exists { &mut out.founded } else { &mut out.dissolved };
            list.extend(now(s.id));
        }
        // Whose paint counts: not that of a state the user has dissolved.
        let state = |id: StateId| now(id).filter(|id| !out.dissolved.contains(id));
        let on_land = |id: CultureId| SettlementId::is_cell(id.0 as u64) && is_land(height_m, SettlementId(id.0).cell_centre());
        for b in self.borders.iter().filter(|b| b.seed == seed) {
            let area = b.area.clone();
            match b.what {
                BorderEdit::State(to) => match to {
                    To::Owner(id) => out.state_paint.extend(state(id).map(|id| Paint { area, to: To::Owner(id) })),
                    _ => out.state_paint.push(Paint { area, to }),
                },
                BorderEdit::Culture(to) if to.owner().is_none_or(on_land) => out.culture_paint.push(Paint { area, to }),
                BorderEdit::Culture(_) => {}
                BorderEdit::Province(to) => match to {
                    To::Owner(id) => out.province_paint.extend(town(id.0).map(|id| Paint { area, to: To::Owner(ProvinceId(id)) })),
                    _ => out.province_paint.push(Paint { area, to }),
                },
                BorderEdit::Claim(id) => out.claims.extend(state(id).map(|state| Claim { area, state })),
                BorderEdit::Religion(_) => {} // later: see `of_religions`
            }
        }
        out
    }

    /// The edits of religions, for the towns there are now.
    pub(super) fn of_religions(&self, seed: u64, society: &Society, cultures: &[Culture], radius_m: f64) -> religion::Edits {
        let owners = self.owners_now(seed, society, radius_m);
        let old = self.old_beliefs_now(seed, cultures, radius_m);
        let town = |id: u32| owners.iter().find(|o| o.0 == id).and_then(|o| o.1);
        let mut out = religion::Edits::default();
        for r in self.religions.iter().filter(|r| r.seed == seed) {
            if r.exists { &mut out.founded } else { &mut out.ended }.extend(town(r.town));
        }
        for b in self.borders.iter().filter(|b| b.seed == seed) {
            let BorderEdit::Religion(to) = b.what else { continue };
            let to = match to {
                To::Owner(id) if id.city().is_some() => id.city().and_then(town).map(|t| To::Owner(ReligionId(t))),
                To::Owner(id) => old.iter().find(|o| o.0 == id).and_then(|o| o.1).map(To::Owner),
                same => Some(same),
            };
            out.paint.extend(to.map(|to| Paint { area: b.area.clone(), to }));
        }
        out
    }

    /// The old beliefs that paint speaks of, and those of which culture each is now: the hearth of
    /// a people can have shifted.
    fn old_beliefs_now(&self, seed: u64, cultures: &[Culture], radius_m: f64) -> Vec<(ReligionId, Option<ReligionId>)> {
        let of = |b: &HandBorder| match b.what {
            BorderEdit::Religion(to) => to.owner().filter(|id| id.people().is_some()),
            _ => None,
        };
        let mut ids: Vec<ReligionId> = self.borders.iter().filter(|b| b.seed == seed).filter_map(of).collect();
        ids.sort_unstable();
        ids.dedup();
        let wanted: Vec<u64> = ids.iter().map(|id| id.0 as u64).collect();
        let things: Vec<u64> = cultures.iter().map(|c| ReligionId::old(c.id.0).0 as u64).collect();
        let now = religion_places(&wanted, &things, radius_m).into_iter().map(|n| n.map(|id| ReligionId(id as u32)));
        ids.into_iter().zip(now).collect()
    }

    /// The edit of the town with this id, if there is one. A new town can stand where another was
    /// taken away: then it is the one that stands.
    pub fn town(&self, seed: u64, id: u32) -> Option<&HandTown> {
        self.town_at(seed, id).map(|i| &self.towns[i].town)
    }

    fn town_at(&self, seed: u64, id: u32) -> Option<usize> {
        let mine = |e: &TownEdit| e.seed == seed && e.town.id.0 == id;
        let stands = self.towns.iter().position(|e| mine(e) && e.town.at.is_some());
        stands.or_else(|| self.towns.iter().position(mine))
    }

    /// Did the user take this town away?
    fn removed(&self, seed: u64, id: u64) -> bool {
        u32::try_from(id).is_ok_and(|id| self.town(seed, id).is_some_and(|t| t.at.is_none()))
    }

    /// The user has ended this state, or taken its seat away.
    fn is_ended(&self, seed: u64, id: StateId) -> bool {
        self.removed(seed, id.0 as u64) || self.states.iter().any(|s| s.seed == seed && s.id == id && !s.exists)
    }

    /// Do both put the same towns into the same cells? If not, a town in a world made with
    /// `other` may have another id by now, or none: edits of it have to wait for the new world.
    pub fn same_towns(&self, other: &AliveEdits) -> bool {
        // A town that is only kept or resized has its old id.
        let changes = |e: &&TownEdit| e.town.at.is_none() || e.town.instead_of != Some(e.town.id);
        let list = |edits: &AliveEdits| edits.towns.iter().filter(changes).map(|e| (e.seed, e.town.id, e.town.instead_of, e.town.at.is_some())).collect::<Vec<_>>();
        list(self) == list(other)
    }

    /// The same, but not names, notes, sounds, landmarks, relations, arms and armies, which don't need the people to be settled again.
    pub fn same_places(&self, other: &AliveEdits) -> bool {
        self.borders == other.borders && self.states == other.states && self.towns == other.towns && self.religions == other.religions && self.roads == other.roads
    }

    /// Let the edits speak of `new` where they spoke of `old`: a town has moved.
    fn renumber(&mut self, seed: u64, old: u32, new: u32) {
        let kinds = SEATS.map(|k| format!("{k:?}"));
        for n in self.names.iter_mut().filter(|n| n.seed == seed && n.id == old as u64 && kinds.contains(&n.kind)) {
            n.id = new as u64;
        }
        for n in self.notes.iter_mut().filter(|n| n.seed == seed && n.id == old as u64 && kinds.contains(&n.kind)) {
            n.id = new as u64;
        }
        for r in self.roads.iter_mut().filter(|r| r.seed == seed) {
            r.of(|id| if id == old { new } else { id });
        }
        for b in self.borders.iter_mut().filter(|b| b.seed == seed && b.what.seat() == Some(old)) {
            b.what = b.what.of(|_| new);
        }
        // That it rules a province or doesn't: `set_province`.
        for b in self.borders.iter_mut().filter(|b| b.seed == seed && matches!(b.what, BorderEdit::Province(_)) && b.area == own_cell(old)) {
            b.area = own_cell(new);
        }
        for s in self.states.iter_mut().filter(|s| s.seed == seed && s.id == StateId(old)) {
            s.id = StateId(new);
        }
        for r in self.religions.iter_mut().filter(|r| r.seed == seed && r.town == old) {
            r.town = new;
        }
        for r in self.relations.iter_mut().filter(|r| r.seed == seed && r.states.contains(&StateId(old))) {
            let [p, q] = r.states.map(|s| if s == StateId(old) { StateId(new) } else { s });
            r.states = pair(p, q);
        }
        for h in self.arms.iter_mut().filter(|h| h.seed == seed && h.state == StateId(old)) {
            h.state = StateId(new);
        }
        for h in self.armies.iter_mut().filter(|h| h.seed == seed) {
            h.now(|id| if id == old { new } else { id });
        }
        for h in self.buildings.iter_mut().filter(|h| h.seed == seed && h.town == old) {
            h.town = new;
        }
    }

    /// After a change of the terrain a town can stand one cell further, and edits find it by
    /// being close. Before anything moves, write down who they mean now.
    fn settle_ids(&mut self, w: &World) {
        let Some(a) = &w.alive else { return };
        let (seed, radius_m) = (w.params.tectonics.seed, w.params.tectonics.radius_m);
        let mut now: Vec<(usize, u64)> = Vec::new();
        for kind in SEATS {
            now.extend(self.names_of(seed, kind, &a.names, radius_m).into_iter().filter_map(|(i, id)| Some((i, id?))));
        }
        for (i, id) in now {
            self.names[i].id = id;
        }
        let notes: Vec<_> = SEATS.into_iter().flat_map(|kind| self.notes_of(seed, kind, &a.names, radius_m)).collect();
        for (i, id) in notes {
            self.notes[i].id = id.unwrap_or(self.notes[i].id);
        }
        let owners = self.owners_now(seed, &a.society, radius_m);
        let now = |id: u32| owners.iter().find(|o| o.0 == id).and_then(|o| o.1).unwrap_or(id);
        for b in self.borders.iter_mut().filter(|b| b.seed == seed) {
            b.what = b.what.of(now);
        }
        for s in self.states.iter_mut().filter(|s| s.seed == seed) {
            s.id = StateId(now(s.id.0));
        }
        for r in self.religions.iter_mut().filter(|r| r.seed == seed) {
            r.town = now(r.town);
        }
        for r in self.roads.iter_mut().filter(|r| r.seed == seed) {
            r.of(now);
        }
        for r in self.relations.iter_mut().filter(|r| r.seed == seed) {
            let [p, q] = r.states.map(|s| StateId(now(s.0)));
            r.states = pair(p, q);
        }
        for h in self.arms.iter_mut().filter(|h| h.seed == seed) {
            h.state = StateId(now(h.state.0));
        }
        for h in self.armies.iter_mut().filter(|h| h.seed == seed) {
            h.now(now);
        }
        for h in self.buildings.iter_mut().filter(|h| h.seed == seed) {
            h.town = now(h.town);
        }
        let old = self.old_beliefs_now(seed, &a.realms.cultures, radius_m);
        for b in self.borders.iter_mut().filter(|b| b.seed == seed) {
            if let BorderEdit::Religion(To::Owner(id)) = &mut b.what {
                *id = old.iter().find(|o| o.0 == *id).and_then(|o| o.1).unwrap_or(*id);
            }
        }
    }

    /// Another town comes to this cell: what the edits said about an earlier one there (its
    /// name, its paint, that its state is dissolved) isn't about this one.
    fn forget(&mut self, seed: u64, id: SettlementId) {
        let kinds = SEATS.map(|k| format!("{k:?}"));
        self.names.retain(|n| n.seed != seed || n.id != id.0 as u64 || !kinds.contains(&n.kind));
        self.notes.retain(|n| n.seed != seed || n.id != id.0 as u64 || !kinds.contains(&n.kind));
        self.roads.retain(|r| r.seed != seed || r.towns().all(|t| t != id.0));
        let about = |b: &HandBorder| b.what.seat() == Some(id.0) || matches!(b.what, BorderEdit::Province(_)) && b.area == own_cell(id.0);
        self.borders.retain(|b| b.seed != seed || !about(b));
        self.states.retain(|s| s.seed != seed || s.id != StateId(id.0));
        self.religions.retain(|r| r.seed != seed || r.town != id.0);
        self.relations.retain(|r| r.seed != seed || !r.states.contains(&StateId(id.0)));
        self.arms.retain(|h| h.seed != seed || h.state != StateId(id.0));
        self.armies.retain(|h| h.seed != seed || h.states().all(|s| s != StateId(id.0)));
        self.buildings.retain(|h| h.seed != seed || h.town != id.0);
    }

    /// The edit of this town, made if there is none yet: then the town stays where it is,
    /// whatever the settings do.
    pub fn keep_town(&mut self, seed: u64, t: &Settlement) -> &mut HandTown {
        let i = self.town_at(seed, t.id.0).unwrap_or_else(|| {
            let town = HandTown { id: t.id, instead_of: Some(t.id), at: Some(t.dir), population: None };
            self.towns.push(TownEdit { seed, town, first: None });
            self.towns.len() - 1
        });
        &mut self.towns[i].town
    }

    /// A new town. The id it gets, or why it can't stand there.
    pub fn add_town(&mut self, w: &World, at: DVec3) -> Result<u32, String> {
        let id = self.free_cell(w, at, None)?;
        let seed = w.params.tectonics.seed;
        // If one was taken away here, that edit stays: it still keeps the generator's town out.
        self.settle_ids(w);
        self.forget(seed, id);
        self.towns.push(TownEdit { seed, town: HandTown { id, instead_of: None, at: Some(at), population: None }, first: None });
        Ok(id.0)
    }

    /// Move a town. It keeps its name, and a seat takes its state along.
    pub fn move_town(&mut self, w: &World, id: u32, at: DVec3) -> Result<u32, String> {
        let new = self.free_cell(w, at, Some(id))?;
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        let t = a.society.settlements.iter().find(|t| t.id.0 == id).ok_or("That town isn't there any more.")?;
        let seed = w.params.tectonics.seed;
        self.settle_ids(w);
        if new.0 != id {
            self.forget(seed, new);
            // Generated names belong to a place, so write the names down.
            let named = self.placed(seed, &a.names, w.params.tectonics.radius_m);
            for kind in SEATS {
                let is_by_hand = named.iter().any(|n| n.1 == (kind, id as u64));
                // "March of Tesil" goes on following the town's name.
                let is_own = kind != Kind::Region || has_own_name(&a.realms, id as u64);
                if let Some(name) = a.name(kind, id).filter(|_| is_own && !is_by_hand) {
                    self.names.push(HandName::new(seed, kind, id, name.clone()));
                }
            }
        }
        let e = self.keep_town(seed, t);
        (e.id, e.at) = (new, Some(at));
        if new.0 != id {
            if let Some(e) = self.towns.iter_mut().find(|e| e.seed == seed && e.town.id == new && e.town.instead_of.is_none()) {
                e.first.get_or_insert(SettlementId(id));
            }
            self.renumber(seed, id, new.0);
        }
        Ok(new.0)
    }

    /// The id with which a town put there by hand began, if it was moved since.
    pub(super) fn first_id(&self, seed: u64, id: u32) -> Option<u32> {
        self.towns.iter().find(|e| e.seed == seed && e.town.id.0 == id)?.first.map(|f| f.0)
    }

    /// Take a town away. Its state, if it is a seat, goes too.
    pub fn remove_town(&mut self, seed: u64, t: &Settlement) {
        self.keep_town(seed, t).at = None;
        let before = self.towns.len();
        self.towns.retain(|e| e.town.at.is_some() || e.town.instead_of.is_some()); // it was never the generator's
        if self.towns.len() < before {
            self.forget(seed, t.id); // or a town nearby would get its name and paint
        }
    }

    /// Give a town back to the generator: it goes where it would be without the edit. Returns
    /// its id there.
    pub fn release_town(&mut self, w: &World, id: u32) -> Result<u32, String> {
        let seed = w.params.tectonics.seed;
        let i = self.town_at(seed, id).ok_or("That town is the generator's already.")?;
        let old = self.towns[i].town.instead_of.ok_or("The generator has no town for this one. You can remove it.")?;
        if old.0 != id && self.towns.iter().any(|e| e.seed == seed && e.town.id == old && e.town.at.is_some()) {
            return Err("Another town stands in its old place now. Move or remove that one first.".into());
        }
        self.settle_ids(w);
        self.towns.remove(i);
        if old.0 != id {
            self.forget(seed, old);
            self.renumber(seed, id, old.0);
        }
        Ok(old.0)
    }

    /// Found a state with this town as its seat, or dissolve the one it rules.
    pub fn set_state(&mut self, w: &World, id: u32, exists: bool) {
        self.settle_ids(w);
        let (seed, id) = (w.params.tectonics.seed, StateId(id));
        self.states.retain(|s| s.seed != seed || s.id != id);
        self.states.push(HandState { seed, id, exists });
    }

    /// Let a religion begin in this town, or end the one that did. The land it had is won by
    /// others or goes back to the old ways.
    pub fn set_religion(&mut self, w: &World, town: u32, exists: bool) {
        self.settle_ids(w);
        let seed = w.params.tectonics.seed;
        self.religions.retain(|r| r.seed != seed || r.town != town);
        self.religions.push(HandReligion { seed, town, exists });
    }

    /// Let this town rule a province of its own, or no longer.
    pub fn set_province(&mut self, w: &World, id: u32, exists: bool) {
        self.settle_ids(w);
        let seed = w.params.tectonics.seed;
        let area = own_cell(id);
        self.borders.retain(|b| b.seed != seed || b.area != area || !matches!(b.what, BorderEdit::Province(_)));
        let to = if exists { To::Owner(ProvinceId(id)) } else { To::Nobody };
        self.borders.push(HandBorder { seed, what: BorderEdit::Province(to), area });
    }

    /// The cell at `at`, if a town (other than `moving`) can go there.
    fn free_cell(&self, w: &World, at: DVec3, moving: Option<u32>) -> Result<SettlementId, String> {
        let a = w.alive.as_ref().ok_or("Nobody lives here.")?;
        let wet = !is_land(&w.tectonics.height_m, at) || w.hydrology.as_ref().is_some_and(|h| lake_share(&h.lake_depth_m, at) > 0.0);
        if wet {
            return Err("That is water. A town needs land.".into());
        }
        let id = SettlementId::at(&society_grid(), at);
        let seed = w.params.tectonics.seed;
        let there = a.society.settlements.iter().map(|t| t.id).filter(|t| self.town(seed, t.0).is_none_or(|e| e.at.is_some()));
        let by_hand = self.towns.iter().filter(|e| e.seed == seed && e.town.at.is_some()).map(|e| e.town.id);
        match there.chain(by_hand).find(|&t| t == id && Some(t.0) != moving) {
            Some(t) => Err(format!("{} already stands there. Towns need about 40 km between them.", a.name(Kind::Settlement, t.0).map_or("Another town", |n| &n.text))),
            None => Ok(id),
        }
    }
}

impl HandRoad {
    fn towns(&self) -> impl Iterator<Item = u32> {
        let towns = match &self.what {
            RoadEdit::Build { from, to, .. } => vec![*from, *to],
            RoadEdit::Remove { ends, .. } => ends.iter().filter_map(|e| if let RoadEnd::Town(id) = e { Some(*id) } else { None }).collect(),
        };
        towns.into_iter()
    }

    /// The same for other towns.
    fn of(&mut self, other: impl Fn(u32) -> u32) {
        match &mut self.what {
            RoadEdit::Build { from, to, .. } => (*from, *to) = (other(*from), other(*to)),
            RoadEdit::Remove { ends, .. } => {
                for e in ends {
                    if let RoadEnd::Town(id) = e {
                        *id = other(*id);
                    }
                }
            }
        }
    }
}

/// A dab of the brush on just this town's cell.
fn own_cell(town: u32) -> Shape {
    Shape::Brush { path: vec![SettlementId(town).cell_centre()], radius_rad: 0.6 * CubeField::<u8> { res: SOCIETY_RES, data: Vec::new() }.spacing_rad() }
}

impl BorderEdit {
    /// The town whose state or province it speaks of.
    pub fn seat(self) -> Option<u32> {
        match self {
            BorderEdit::State(to) => to.owner().map(|s| s.0),
            BorderEdit::Claim(id) => Some(id.0),
            BorderEdit::Province(to) => to.owner().map(|p| p.0),
            BorderEdit::Religion(to) => to.owner().and_then(|r| r.city()),
            BorderEdit::Culture(_) => None,
        }
    }

    /// The same for another town.
    fn of(self, other: impl Fn(u32) -> u32) -> BorderEdit {
        match self {
            BorderEdit::State(To::Owner(id)) => BorderEdit::State(To::Owner(StateId(other(id.0)))),
            BorderEdit::Claim(id) => BorderEdit::Claim(StateId(other(id.0))),
            BorderEdit::Province(To::Owner(id)) => BorderEdit::Province(To::Owner(ProvinceId(other(id.0)))),
            BorderEdit::Religion(To::Owner(id)) if id.city().is_some() => BorderEdit::Religion(To::Owner(ReligionId(other(id.0)))),
            same => same,
        }
    }
}

impl HandName {
    fn new(seed: u64, kind: Kind, id: u32, name: Name) -> Self {
        HandName { seed, kind: format!("{kind:?}"), id: id as u64, text: name.text, ascii: name.ascii, say: name.say, gloss: name.gloss }
    }
}

/// `places` for religions: founded ones go with their town, old beliefs with a hearth.
fn religion_places(edits: &[u64], things: &[u64], radius_m: f64) -> Vec<Option<u64>> {
    let mut out = vec![None; edits.len()];
    // (hearth or town, reach, back to an id)
    type Side = (fn(ReligionId) -> Option<u32>, f64, fn(u32) -> ReligionId);
    let sides: [Side; 2] = [(ReligionId::city, TOWN_REACH_KM, ReligionId), (ReligionId::people, HEARTH_REACH_KM, ReligionId::old)];
    for (cell, reach_km, id_of) in sides {
        let cell = |id: u64| cell(ReligionId(u32::try_from(id).ok()?)).map(|c| c as u64);
        let mine: Vec<usize> = (0..edits.len()).filter(|&i| cell(edits[i]).is_some()).collect();
        let ids: Vec<u64> = mine.iter().filter_map(|&i| cell(edits[i])).collect();
        let cells: Vec<u64> = things.iter().filter_map(|&t| cell(t)).collect();
        for (i, found) in mine.into_iter().zip(places(&ids, &cells, reach_km * 1000.0 / radius_m)) {
            out[i] = found.map(|c| id_of(c as u32).0 as u64);
        }
    }
    out
}

/// `places` for landmarks: each looks among those of its own kind. One placed by hand is there
/// or it isn't; nothing else takes its name.
pub(super) fn landmark_places(edits: &[u64], things: &[u64], reach_rad: f64) -> Vec<Option<u64>> {
    let mut out: Vec<Option<u64>> = edits.iter().map(|e| things.contains(e).then_some(*e)).collect();
    for kind in LandmarkKind::ALL {
        let cell = |id: u64| landmarks::of_key(u32::try_from(id).ok()?).filter(|k| k.0 == kind && !k.2).map(|k| k.1 as u64);
        let mine: Vec<usize> = (0..edits.len()).filter(|&i| cell(edits[i]).is_some()).collect();
        let ids: Vec<u64> = mine.iter().filter_map(|&i| cell(edits[i])).collect();
        let cells: Vec<u64> = things.iter().filter_map(|&t| cell(t)).collect();
        for (i, found) in mine.into_iter().zip(places(&ids, &cells, reach_rad)) {
            out[i] = found.map(|c| landmarks::key(kind, c as u32, false) as u64);
        }
    }
    out
}

/// Edits without a place in the world as it is now.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Waiting<'a> {
    pub names: Vec<&'a HandName>,
    pub notes: Vec<&'a HandNote>,
    pub relations: usize,
    pub arms: usize,
    /// Also those whose war is over.
    pub armies: usize,
    /// Roads that can't be built: a town isn't there, or no way over land leads to the other one.
    pub roads: Vec<&'a HandRoad>,
    pub towns: usize,
    pub borders: usize,
    /// States and religions founded by hand.
    pub founded: usize,
    pub landmarks: usize,
}

/// A name as the user typed it. `None` when there is nothing in it.
pub fn typed(text: &str) -> Option<Name> {
    let text: String = text.split(|c: char| c.is_whitespace() || c.is_control()).filter(|w| !w.is_empty()).collect::<Vec<_>>().join(" ").chars().take(LONGEST).collect();
    let ascii: String = text.chars().map(plain).collect();
    (!text.is_empty()).then_some(Name { text, ascii, say: String::new(), gloss: None })
}

/// The letter without its marks ("é" → "e"); anything unknown becomes "?".
fn plain(c: char) -> char {
    if c.is_ascii() {
        return c;
    }
    let small = c.to_lowercase().next().unwrap_or(c);
    let found = [
        ('a', "àáâãäåāăąæ"),
        ('c', "çćĉċč"),
        ('d', "ďđð"),
        ('e', "èéêëēĕėęě"),
        ('g', "ĝğġģ"),
        ('h', "ĥħ"),
        ('i', "ìíîïĩīĭįı"),
        ('j', "ĵ"),
        ('k', "ķ"),
        ('l', "ĺļľŀł"),
        ('n', "ñńņňŋ"),
        ('o', "òóôõöøōŏőœ"),
        ('r', "ŕŗř"),
        ('s', "śŝşšșß"),
        ('t', "ţťŧțþ"),
        ('u', "ùúûüũūŭůűų"),
        ('w', "ŵ"),
        ('y', "ýÿŷ"),
        ('z', "źżž"),
        ('\'', "ʼʻ’‘"),
        ('-', "–—"),
    ]
    .iter()
    .find(|(_, marked)| marked.contains(small));
    match found {
        Some((p, _)) if c != small => p.to_ascii_uppercase(),
        Some((p, _)) => *p,
        None => '?',
    }
}

/// Is this name given by hand?
pub fn by_hand(w: &World, kind: Kind, id: u32) -> bool {
    index_of(w, kind, id).is_some()
}

/// Notes by hand, by kind and id of the thing.
pub type Notes<'a> = BTreeMap<(Kind, u32), &'a str>;

/// What the user wrote about this thing. Empty if nothing.
pub fn note(w: &World, kind: Kind, id: u32) -> &str {
    let Some(a) = &w.alive else { return "" };
    if kind == Kind::Landmark {
        return a.landmark(id).map_or("", |l| &l.note);
    }
    let p = &w.params;
    let placed = p.alive.edits.notes_of(p.tectonics.seed, kind, &a.names, p.tectonics.radius_m);
    placed.into_iter().find(|n| n.1 == Some(id as u64)).map_or("", |(i, _)| &p.alive.edits.notes[i].text)
}

/// All notes that have a place now, but not those of landmarks.
pub fn notes(w: &World) -> Notes<'_> {
    let (p, Some(a)) = (&w.params, &w.alive) else { return BTreeMap::new() };
    let edits = &p.alive.edits;
    let of = |kind| edits.notes_of(p.tectonics.seed, kind, &a.names, p.tectonics.radius_m).into_iter().filter_map(move |(i, id)| Some(((kind, id? as u32), edits.notes[i].text.as_str())));
    Kind::ALL.into_iter().flat_map(of).collect()
}

/// Did the user choose how this culture sounds?
pub fn sound_by_hand(w: &World, culture: u32) -> bool {
    sound_index_of(w, culture).is_some()
}

/// The edit that names this thing now.
fn index_of(w: &World, kind: Kind, id: u32) -> Option<usize> {
    let p = &w.params;
    let placed = p.alive.edits.placed(p.tectonics.seed, &w.alive.as_ref()?.names, p.tectonics.radius_m);
    placed.into_iter().find(|(_, t)| *t == (kind, id as u64)).map(|(i, _)| i)
}

fn sound_index_of(w: &World, culture: u32) -> Option<usize> {
    let p = &w.params;
    let placed = p.alive.edits.sounds_of(p.tectonics.seed, &w.alive.as_ref()?.realms.cultures, p.tectonics.radius_m);
    placed.into_iter().find(|s| s.1 == culture).map(|(i, _)| i)
}

/// Take over the names, notes, sounds and landmarks of these edits. Only what they change gets another name. Works
/// without people too. The other edits of the world stay: they need `settle_again`.
pub fn set_names(w: &mut World, edits: &AliveEdits) {
    let (seed, radius_m) = (w.params.tectonics.seed, w.params.tectonics.radius_m);
    let before = w.params.alive.edits.clone();
    w.params.alive.edits.names = edits.names.clone();
    w.params.alive.edits.sounds = edits.sounds.clone();
    w.params.alive.edits.landmarks = edits.landmarks.clone();
    w.params.alive.edits.notes = edits.notes.clone();
    w.params.alive.edits.relations = edits.relations.clone();
    w.params.alive.edits.arms = edits.arms.clone();
    w.params.alive.edits.armies = edits.armies.clone();
    w.params.alive.edits.buildings = edits.buildings.clone();
    let edits = &w.params.alive.edits;
    let Some(a) = w.alive.as_mut().filter(|_| before != *edits) else { return };
    let (realms, cultures) = (&a.realms, &a.realms.cultures);
    let (was, now) = (before.presets(seed, cultures, radius_m), edits.presets(seed, cultures, radius_m));
    // Languages nobody touched stay as the file has them.
    let touched = |c: u32| was.iter().chain(&now).any(|s| s.0 == c);
    let made = tongues_of(cultures, &now).into_iter().zip(cultures).zip(&a.tongues);
    let tongues: Vec<Tongue> = made.map(|((new, c), old)| if touched(c.id.0) { new } else { old.clone() }).collect();
    let mut rows = a.names.clone();
    if before.landmarks != edits.landmarks {
        a.landmarks = edits.on_landmarks(seed, &a.landmarks, radius_m);
        find_cultures(&mut a.landmarks, realms);
        rows.retain(|n| n.kind != Kind::Landmark);
        rows.extend(landmark_rows(&a.landmarks));
        rows.sort_by_key(|n| (n.kind, n.id));
    }
    let old = Before { names: &a.names, cultures, tongues: &a.tongues, edits: &before, arms: &[], states: &[] };
    a.names = give_names(seed, radius_m, edits, realms, &a.landmarks, &tongues, rows, Some(old));
    a.tongues = tongues;
    // Only when it is about them: a new name must not change what an older build worked out.
    if (&before.relations, &before.arms, &before.armies) != (&edits.relations, &edits.arms, &edits.armies) {
        super::last_step(a, seed, radius_m, &w.params.alive);
    }
}

/// A direction, not rubbish from a damaged file.
fn is_somewhere(d: DVec3) -> bool {
    (d.length() - 1.0).abs() < 1e-3
}

/// Give a thing this name. Does nothing when the thing doesn't exist.
pub fn rename(w: &mut World, kind: Kind, id: u32, name: Name) {
    if w.alive.as_ref().is_none_or(|a| a.name(kind, id).is_none()) {
        return;
    }
    let mut edits = w.params.alive.edits.clone();
    if let Some(i) = index_of(w, kind, id) {
        edits.names.remove(i);
    }
    let seed = w.params.tectonics.seed;
    edits.names.push(HandName::new(seed, kind, id, name));
    set_names(w, &edits);
}

/// Back to a name from the generator. (If another name by hand waited for this place, it gets it.)
pub fn unname(w: &mut World, kind: Kind, id: u32) {
    let Some(i) = index_of(w, kind, id) else { return };
    let mut edits = w.params.alive.edits.clone();
    edits.names.remove(i);
    set_names(w, &edits);
}

/// The generator's next idea for this thing.
pub fn another_name(w: &World, kind: Kind, id: u32) -> Option<Name> {
    let a = w.alive.as_ref()?;
    let n = a.named(kind, id)?;
    let mut book = book_of(w.params.tectonics.seed, &a.realms.cultures, &a.tongues);
    for other in a.names.iter().filter(|m| !std::ptr::eq(*m, n)) {
        book.restore(other.key(), other.name.clone());
    }
    book.next_choice(&n.request(), &n.name.text)
}

/// Let a culture's language sound like this (`None` = as generated). Languages that descend
/// from it change along. Everything named in them gets a new name, except by hand.
pub fn set_sound(w: &mut World, culture: u32, preset: Option<Preset>) {
    let mut edits = w.params.alive.edits.clone();
    if let Some(i) = sound_index_of(w, culture) {
        edits.sounds.remove(i);
    }
    if let Some(p) = preset {
        edits.sounds.push(HandSound { seed: w.params.tectonics.seed, culture, preset: p.name().into() });
    }
    set_names(w, &edits);
}

pub(super) fn preset(name: &str) -> Option<Preset> {
    Preset::ALL.into_iter().find(|p| p.name() == name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::{AliveParams, populate, settle_again, tests::peopled_world};
    use std::collections::BTreeSet;

    #[test]
    fn typed_names_are_cleaned() {
        let n = typed("  Łódź   nad  Øre ").unwrap();
        assert_eq!((n.text.as_str(), n.ascii.as_str()), ("Łódź nad Øre", "Lodz nad Ore"));
        assert!(typed("  ").is_none());
    }

    #[test]
    fn edits_find_the_nearest_place_in_any_order() {
        // Neighbouring cells along a cube edge row; 40 km apart on Earth.
        let things = [100, 103, 400];
        assert_eq!(places(&[100, 104, 90_000], &things, 0.01), [Some(100), Some(103), None]);
        assert_eq!(places(&[90_000, 104, 100], &things, 0.01), [None, Some(103), Some(100)]);
        // Two for one place: the closer one gets it, the other waits.
        assert_eq!(places(&[105, 104], &[103], 0.02), [None, Some(103)]);
        // A damaged id waits.
        assert_eq!(places(&[u64::MAX, 396_294], &things, 9.0), [None, None]);
    }

    #[test]
    fn names_and_sounds_by_hand_stay() {
        let mut w = peopled_world();
        let first = w.alive.clone().unwrap();
        let (town, state) = (first.society.settlements[0].id.0, first.realms.states[0].id.0);
        let text = |w: &World, k, id| w.alive.as_ref().unwrap().name(k, id).unwrap().text.clone();

        rename(&mut w, Kind::Settlement, town, typed("Nieuw Thisîn").unwrap());
        let idea = another_name(&w, Kind::State, state).unwrap();
        assert_ne!(idea.text, text(&w, Kind::State, state));
        rename(&mut w, Kind::State, state, idea.clone());
        assert!(by_hand(&w, Kind::Settlement, town) && by_hand(&w, Kind::State, state));

        // Another sound for the first culture: its names change, those by hand don't.
        let culture = first.realms.cultures[0].id.0;
        let Tongue::Own { preset: old } = &first.tongues[0] else { panic!("the first culture has a language of its own") };
        let new = Preset::ALL.into_iter().find(|p| p.name() != old).unwrap();
        set_sound(&mut w, culture, Some(new));
        assert_eq!(text(&w, Kind::Settlement, town), "Nieuw Thisîn");
        assert_eq!(text(&w, Kind::State, state), idea.text);
        assert_ne!(text(&w, Kind::People, culture), first.name(Kind::People, culture).unwrap().text);
        let now = w.alive.clone().unwrap();
        for (a, b) in first.names.iter().zip(&now.names) {
            assert!(a.kind == b.kind && a.id == b.id && a.culture == b.culture);
        }

        // Settling again with the same settings changes nothing.
        assert!(settle_again(&w, &w.params.alive, &|_| true).unwrap() == now);
        // All of it comes back when the world is generated again, and from the file.
        let again = populate(&w, &|_| true).unwrap();
        assert!(again.tongues == now.tongues);
        assert_eq!(again.name(Kind::Settlement, town).unwrap().text, "Nieuw Thisîn");
        assert_eq!(again.name(Kind::State, state).unwrap().text, idea.text);
        // Where two things want one generated name, the order they were named in decides.
        let same = again.names.iter().zip(&now.names).filter(|(a, b)| a == b).count();
        assert!(same * 100 >= now.names.len() * 97, "{same} of {} names the same", now.names.len());
        let back = crate::file::from_file(&crate::file::to_file(&w)).unwrap();
        assert!(back.params.alive == w.params.alive && back.alive == w.alive);

        // Edits of another seed change nothing here, and what isn't by hand can't be undone.
        let mut elsewhere = w.params.alive.edits.clone();
        elsewhere.names.push(HandName { seed: 99, ..elsewhere.names[0].clone() });
        set_names(&mut w, &elsewhere);
        assert!(w.alive.as_ref().unwrap().names == now.names);
        w.params.alive.edits.names.pop();
        unname(&mut w, Kind::Settlement, first.society.settlements[1].id.0);
        assert!(w.alive.as_ref().unwrap().names == now.names);

        // More towns: those that were there keep their names.
        let mut denser = w.params.alive.clone();
        denser.settle.settlement_density = 1.5;
        let more = settle_again(&w, &denser, &|_| true).unwrap();
        assert!(more.names.len() > now.names.len());
        for n in &now.names {
            let Some(m) = more.named(n.kind, n.id as u32) else { continue };
            // A province's name tells what it is, and that can change with its borders. A bridge can
            // have a new town beside it, and its name.
            assert!(m.name.text == n.name.text || matches!(n.kind, Kind::Region | Kind::Landmark), "{:?}: {} was {}", n.kind, m.name.text, n.name.text);
        }

        // And back to what it was.
        set_sound(&mut w, culture, None);
        unname(&mut w, Kind::Settlement, town);
        unname(&mut w, Kind::State, state);
        assert!(w.params.alive.edits == AliveEdits::default());
        let last = w.alive.as_ref().unwrap();
        assert!(last.tongues == first.tongues);
        let same = last.names.iter().zip(&first.names).filter(|(a, b)| a == b).count();
        assert!(same * 100 >= first.names.len() * 97, "{same} of {} names the same", first.names.len());
    }

    #[test]
    fn a_wetter_climate_renames_nobody() {
        use crate::climate_by_hand::{Change, apply};
        let mut w = peopled_world();
        let before = w.alive.clone().unwrap();
        let mut strokes = crate::climate_by_hand::ClimateEdits::default();
        let rain = Change::Paint { warmer_c: 4.0, rain: 3.0, season: Default::default() };
        for t in before.society.settlements.iter().step_by(before.society.settlements.len() / 4 + 1) {
            strokes.add(vec![t.dir], 4000.0, rain, w.params.tectonics.seed).unwrap();
        }
        let planet = w.params.planet;
        apply(&mut w, &planet, &strokes);
        let after = settle_again(&w, &w.params.alive, &|_| true).unwrap();
        assert!(after.realms.cultures.iter().any(|c| before.realms.cultures.iter().all(|b| b.id != c.id)), "no people began elsewhere, so this tests nothing");
        let mut still_there = 0;
        for n in before.names.iter().filter(|n| matches!(n.kind, Kind::Settlement | Kind::State | Kind::People | Kind::River)) {
            let Some(m) = after.named(n.kind, n.id as u32) else { continue };
            assert_eq!(m.name.text, n.name.text, "{:?}", n.kind);
            still_there += 1;
        }
        assert!(still_there > 20);
        // The same when the land is made again.
        let again = crate::alive::populate_again(&w, &before, &w.params.alive.edits, &|_| true).unwrap();
        assert!(again.names == after.names);
    }

    /// Borders, states and towns by hand, on a real (small) world and through the file.
    #[test]
    fn borders_states_and_towns_by_hand() {
        let w = peopled_world();
        let seed = w.params.tectonics.seed;
        let first = w.alive.clone().unwrap();
        let again = |w: &World, change: &dyn Fn(&mut AliveEdits, &World)| {
            let mut p = w.params.alive.clone();
            change(&mut p.edits, w);
            let mut out = w.clone();
            out.alive = settle_again(w, &p, &|_| true);
            out.params.alive = p;
            out
        };
        let state_at = |w: &World, d: DVec3| w.alive.as_ref().unwrap().state_at(d).map(|s| s.id);
        let same_names = |a: &World, b: &World| {
            let (a, b) = (a.alive.as_ref().unwrap(), b.alive.as_ref().unwrap());
            // A border moves roads, and a bridge that is now beside a town has the town's name.
            let after = |w: &super::super::Alive, id: u64| w.landmarks.iter().find(|l| l.key() as u64 == id).and_then(|l| l.after);
            let other = |n: &&Named| n.kind == Kind::Region || n.kind == Kind::Landmark && after(a, n.id) != after(b, n.id);
            let changed: Vec<_> = a.names.iter().filter(|n| !other(n)).filter(|n| b.named(n.kind, n.id as u32).is_some_and(|m| m.culture == n.culture && m.name.text != n.name.text)).collect();
            assert!(changed.is_empty(), "{changed:?}");
        };

        // One state's seat goes to the other, as paint.
        let (mine, yours) = (&first.realms.states[0], &first.realms.states[1]);
        let dab = |d: DVec3| Shape::Brush { path: vec![d], radius_rad: 0.03 };
        let painted = again(&w, &|e, _| e.borders.push(HandBorder { seed, area: dab(yours.seat), what: BorderEdit::State(To::Owner(mine.id)) }));
        assert_eq!(state_at(&painted, yours.seat), Some(mine.id));
        same_names(&w, &painted);
        // Generating and the file give the same.
        let fresh = populate(&painted, &|_| true).unwrap();
        assert!(fresh.realms == painted.alive.as_ref().unwrap().realms);
        let back = crate::file::from_file(&crate::file::to_file(&painted)).unwrap();
        assert!(back.params.alive == painted.params.alive && back.alive == painted.alive);
        // Paint of another seed, and of a state that isn't there, does nothing.
        let nothing = again(&w, &|e, _| {
            e.borders.push(HandBorder { seed: 99, area: dab(yours.seat), what: BorderEdit::State(To::Nobody) });
            e.borders.push(HandBorder { seed, area: dab(yours.seat), what: BorderEdit::State(To::Owner(StateId(u32::MAX))) });
        });
        assert!(nothing.alive.as_ref().unwrap().realms == first.realms);
        assert_eq!(nothing.params.alive.edits.waiting(&nothing).borders, 1);

        // Dissolved: nobody mentions it, not even paint. Then founded again.
        let without = again(&painted, &|e, _| e.set_state(&painted, mine.id.0, false));
        assert!(without.alive.as_ref().unwrap().realms.states.iter().all(|s| s.id != mine.id));
        let with = again(&without, &|e, _| e.set_state(&without, mine.id.0, true));
        assert_eq!(state_at(&with, yours.seat), Some(mine.id));

        // The seat moves; name, state and paint come along.
        let old = *first.society.settlements.iter().find(|t| t.id.0 == mine.id.0).unwrap();
        let grid = society_grid();
        let to = (0..grid.n).map(|a| grid.dir[a]).filter(|&d| d.angle_between(old.dir) > 0.02 && w.tectonics.height_m.sample(d) > 200.0);
        let to = to.filter(|&d| first.society.settlements.iter().all(|t| t.dir.angle_between(d) > 0.02) && w.hydrology.as_ref().unwrap().lake_depth_m.nearest(d) <= 0.0);
        let to = to.min_by(|p, q| p.angle_between(old.dir).total_cmp(&q.angle_between(old.dir))).unwrap();
        let mut p = painted.params.alive.clone();
        let id = p.edits.move_town(&painted, old.id.0, to).unwrap();
        let mut moved = painted.clone();
        moved.alive = settle_again(&painted, &p, &|_| true);
        moved.params.alive = p.clone();
        let a = moved.alive.as_ref().unwrap();
        for kind in [Kind::Settlement, Kind::State] {
            assert_eq!(a.name(kind, id).unwrap().text, first.name(kind, old.id.0).unwrap().text);
            assert!(a.name(kind, old.id.0).is_none());
        }
        assert!(a.realms.states.iter().any(|s| s.id.0 == id && s.seat == to && s.great == mine.great && s.moved_from == Some(mine.id)));
        assert_eq!(state_at(&moved, yours.seat), Some(StateId(id)));
        assert_eq!(a.society.settlements.len(), first.society.settlements.len());
        assert!(p.edits.move_town(&moved, id, yours.seat).unwrap_err().contains("already stands"));
        // Back where it was.
        assert_eq!(p.edits.release_town(&moved, id), Ok(old.id.0));
        assert!(p.edits.towns.is_empty() && p.edits.borders == painted.params.alive.edits.borders);

        // A town gets a province of its own, with a name by hand; then it loses it again.
        let rules = |w: &World, id: u32| w.alive.as_ref().unwrap().realms.provinces.iter().any(|p| p.id.0 == id);
        let small = first.society.settlements.iter().rev().find(|t| first.state_at(t.id.cell_centre()).is_some() && !rules(&w, t.id.0)).unwrap();
        let mut with = again(&w, &|e, w| e.set_province(w, small.id.0, true));
        let a = with.alive.as_ref().unwrap();
        assert!(rules(&with, small.id.0) && a.realms.state == first.realms.state);
        assert!(!a.name(Kind::Region, small.id.0).unwrap().text.is_empty());
        rename(&mut with, Kind::Region, small.id.0, typed("The Vale").unwrap());
        rename(&mut with, Kind::Settlement, mine.id.0, typed("Newhall").unwrap());
        let a = with.alive.as_ref().unwrap();
        assert_eq!((a.name(Kind::Region, small.id.0).unwrap().text.as_str(), a.name(Kind::Region, mine.id.0).unwrap().text.as_str()), ("The Vale", "Newhall Crownland"));
        let back = crate::file::from_file(&crate::file::to_file(&with)).unwrap();
        assert!(back.params.alive == with.params.alive && back.alive == with.alive);
        let gone = again(&with, &|e, w| e.set_province(w, small.id.0, false));
        assert!(gone.params.alive.edits.borders.len() == 1 && gone.alive.as_ref().unwrap().realms == first.realms);
        assert_eq!(gone.params.alive.edits.waiting(&gone).names.len(), 1, "the name waits for its province");

        // A new town founds a state, then both go.
        let mut p = w.params.alive.clone();
        let id = p.edits.add_town(&w, to).unwrap();
        p.edits.set_state(&w, id, true);
        let mut new = w.clone();
        new.alive = settle_again(&w, &p, &|_| true);
        new.params.alive = p.clone();
        same_names(&w, &new);
        assert_eq!(state_at(&new, SettlementId(id).cell_centre()), Some(StateId(id)));
        let t = *new.alive.as_ref().unwrap().society.settlements.iter().find(|t| t.id.0 == id).unwrap();
        p.edits.remove_town(seed, &t);
        assert!(p.edits.towns.is_empty());
        assert!(settle_again(&new, &p, &|_| true).unwrap().realms == first.realms);
        let sea = first.nature.iter().find(|n| n.what == crate::alive::What::Ocean).unwrap().at;
        assert!(p.edits.add_town(&w, sea).unwrap_err().contains("water"));
    }

    fn settled(w: &World, edits: &AliveEdits) -> World {
        let mut out = w.clone();
        out.params.alive.edits = edits.clone();
        out.alive = settle_again(w, &out.params.alive, &|_| true);
        out
    }

    fn town_of(w: &World, id: u32) -> Option<Settlement> {
        w.alive.as_ref().unwrap().society.settlements.iter().find(|t| t.id.0 == id).copied()
    }

    fn name_of(w: &World, kind: Kind, id: u32) -> String {
        w.alive.as_ref().unwrap().name(kind, id).map_or(String::new(), |n| n.text.clone())
    }

    fn rules(w: &World, id: u32) -> bool {
        w.alive.as_ref().unwrap().realms.states.iter().any(|s| s.id.0 == id)
    }

    /// Dry land without a town, close to `near` but at least `least` radians away.
    fn free_land(w: &World, near: DVec3, least: f64) -> DVec3 {
        let (grid, a, hy) = (society_grid(), w.alive.as_ref().unwrap(), w.hydrology.as_ref().unwrap());
        let ok = |d: &DVec3| {
            let dry = w.tectonics.height_m.sample(*d) > 200.0 && hy.lake_depth_m.nearest(*d) <= 0.0;
            d.angle_between(near) > least && dry && a.society.settlements.iter().all(|t| t.dir.angle_between(*d) > 0.012)
        };
        grid.dir.iter().copied().filter(ok).min_by(|p, q| p.angle_between(near).total_cmp(&q.angle_between(near))).unwrap()
    }

    /// Several edits of one cell: each means the town it was made for (review of stage 4).
    #[test]
    fn edits_dont_pass_to_another_town() {
        let w = peopled_world();
        let (seed, a) = (w.params.tectonics.seed, w.alive.clone().unwrap());
        let count = |w: &World| w.alive.as_ref().unwrap().society.settlements.len();
        let (s0, s1) = (a.realms.states[0].id.0, a.realms.states[1].id.0);

        // A new town where a capital stood isn't its copy, and the capital can't go back there.
        let capital = town_of(&w, s0).unwrap();
        let mut e = AliveEdits::default();
        let new = e.move_town(&w, s0, free_land(&w, capital.dir, 0.03)).unwrap();
        assert!(!e.same_towns(&AliveEdits::default()));
        let moved = settled(&w, &e);
        assert_eq!(e.add_town(&moved, capital.dir), Ok(s0));
        let both = settled(&moved, &e);
        let (there, here) = (town_of(&both, new).unwrap(), town_of(&both, s0).unwrap());
        assert!(there.population == capital.population && there.capital && !here.capital && here.population < capital.population / 2);
        assert_ne!(name_of(&both, Kind::Settlement, s0), name_of(&w, Kind::Settlement, s0));
        assert_eq!(count(&both), count(&w) + 1);
        assert!(e.clone().release_town(&both, new).unwrap_err().contains("old place"));
        // A seat that comes to the cell of a town that was taken away rules on, and a state whose
        // seat was taken away doesn't come back with a new town there.
        let plain = *a.society.settlements.iter().find(|t| !rules(&w, t.id.0)).unwrap();
        let mut e = AliveEdits::default();
        e.remove_town(seed, &plain);
        let empty = settled(&w, &e);
        assert_eq!(e.move_town(&empty, s0, plain.dir), Ok(plain.id.0));
        assert!(rules(&settled(&empty, &e), plain.id.0));
        let mut e = AliveEdits::default();
        e.remove_town(seed, &capital);
        let empty = settled(&w, &e);
        assert_eq!(e.add_town(&empty, capital.dir), Ok(s0));
        assert!(!rules(&settled(&empty, &e), s0));

        // Taken away, built anew, taken away again: the generator's town stays away.
        let t = *a.society.settlements.iter().find(|t| !rules(&w, t.id.0)).unwrap();
        let mut e = AliveEdits::default();
        e.remove_town(seed, &t);
        let gone = settled(&w, &e);
        let id = e.add_town(&gone, t.dir).unwrap();
        let anew = settled(&gone, &e);
        assert!(id == t.id.0 && e.town(seed, id).unwrap().at.is_some());
        e.remove_town(seed, &town_of(&anew, id).unwrap());
        assert!(town_of(&settled(&anew, &e), id).is_none());

        // A seat that comes to the place of a dissolved state rules on.
        let mut e = AliveEdits::default();
        e.set_state(&w, s1, false);
        let without = settled(&w, &e);
        e.remove_town(seed, &town_of(&without, s1).unwrap());
        let empty = settled(&without, &e);
        assert_eq!(e.move_town(&empty, s0, town_of(&w, s1).unwrap().dir), Ok(s1));
        let there = settled(&empty, &e);
        assert!(rules(&there, s1) && name_of(&there, Kind::State, s1) == name_of(&w, Kind::State, s0));

        // A name goes with its town, not to the town next door.
        let mut named = w.clone();
        rename(&mut named, Kind::Settlement, t.id.0, typed("Foobar").unwrap());
        let mut e = named.params.alive.edits.clone();
        let grid = society_grid();
        let dry = |n: &&u32| w.tectonics.height_m.sample(grid.dir[**n as usize]) > 0.0 && w.hydrology.as_ref().unwrap().lake_depth_m.nearest(grid.dir[**n as usize]) <= 0.0;
        let beside = grid.dir[*grid.neighbors(grid.nearest_node(t.dir)).iter().find(dry).unwrap() as usize];
        let neighbour = e.add_town(&named, beside).unwrap();
        let two = settled(&named, &e);
        e.remove_town(seed, &t);
        let one = settled(&two, &e);
        assert_eq!(name_of(&two, Kind::Settlement, t.id.0), "Foobar");
        assert_eq!(name_of(&one, Kind::Settlement, neighbour), name_of(&two, Kind::Settlement, neighbour));
        assert!(e.waiting(&one).names.is_empty());
    }

    /// The terrain has changed and a town stands one cell further: its edits move with it.
    #[test]
    fn edits_under_an_older_id_move_too() {
        let w = peopled_world();
        let (seed, a) = (w.params.tectonics.seed, w.alive.clone().unwrap());
        let grid = society_grid();
        let t = *a.society.settlements.iter().find(|t| !rules(&w, t.id.0)).unwrap();
        let older = grid.node_sample[grid.neighbors(grid.nearest_node(t.dir))[0] as usize];
        let far = a.realms.states[1].seat;
        let area = Shape::Brush { path: vec![far], radius_rad: 0.03 };
        let mut e = AliveEdits::default();
        e.states.push(HandState { seed, id: StateId(older), exists: true });
        e.borders.push(HandBorder { seed, what: BorderEdit::State(To::Owner(StateId(older))), area });
        e.names.push(HandName::new(seed, Kind::Settlement, older, typed("Foobar").unwrap()));
        let before = settled(&w, &e);
        assert!(rules(&before, t.id.0) && name_of(&before, Kind::Settlement, t.id.0) == "Foobar");

        let id = e.move_town(&before, t.id.0, free_land(&before, t.dir, 0.03)).unwrap();
        let after = settled(&before, &e);
        assert!(rules(&after, id) && name_of(&after, Kind::Settlement, id) == "Foobar");
        assert_eq!(after.alive.as_ref().unwrap().state_at(far).map(|s| s.id.0), Some(id));
        let (one, other) = (before.alive.as_ref().unwrap(), after.alive.as_ref().unwrap());
        let first = other.realms.states.iter().find(|s| s.id.0 == id).unwrap().moved_from;
        assert_eq!(first, Some(StateId(t.id.0)));
        assert!(super::super::colour_of(one, Kind::State, t.id.0).is_some());

        // Its luck and its arms are those of the state it always was, however often it moves.
        let arms = |w: &World, id: u32| w.alive.as_ref().unwrap().arms(StateId(id)).unwrap().own;
        let next = e.move_town(&after, id, free_land(&after, t.dir, 0.05)).unwrap();
        let later = settled(&after, &e);
        assert_eq!(later.alive.as_ref().unwrap().realms.states.iter().find(|s| s.id.0 == next).unwrap().moved_from, first);
        assert!(arms(&after, id) == arms(&before, t.id.0) && arms(&later, next) == arms(&before, t.id.0));
        // And after undo.
        assert!(arms(&settled(&later, &before.params.alive.edits), t.id.0) == arms(&before, t.id.0));
    }

    /// One dab of paint on the place a culture comes from takes that land, not the culture.
    #[test]
    fn a_culture_survives_paint_on_its_hearth() {
        let w = peopled_world();
        let (seed, a) = (w.params.tectonics.seed, w.alive.clone().unwrap());
        for c in &a.realms.cultures[..2] {
            let mut e = AliveEdits::default();
            let area = Shape::Brush { path: vec![c.hearth], radius_rad: 125_000.0 / w.params.tectonics.radius_m };
            e.borders.push(HandBorder { seed, what: BorderEdit::Culture(To::Nobody), area });
            let after = settled(&w, &e);
            let now = after.alive.as_ref().unwrap().realms.cultures.iter().find(|d| d.id == c.id).unwrap();
            println!("{:.0} -> {:.0} km²", c.land_km2, now.land_km2);
            assert!(now.land_km2 > 0.8 * c.land_km2, "{} -> {}", c.land_km2, now.land_km2);
        }
    }

    /// A seat that moves takes its province along, name and all; and one that shall rule none
    /// doesn't get one again.
    #[test]
    fn a_province_moves_with_its_seat() {
        let w = peopled_world();
        let a = w.alive.clone().unwrap();
        let state_seat = |id: u32| a.realms.states.iter().any(|s| s.id.0 == id);
        let seats: Vec<u32> = a.realms.provinces.iter().map(|p| p.id.0).filter(|&id| !state_seat(id)).collect();
        let (keeps, ends) = (seats[0], seats[seats.len() - 1]);
        let mut edits = AliveEdits::default();
        edits.set_province(&w, ends, false);
        let w = settled(&w, &edits);
        assert!(w.alive.as_ref().unwrap().realms.provinces.iter().all(|p| p.id.0 != ends));
        let at = |id: u32| free_land(&w, town_of(&w, id).unwrap().dir, 0.007);
        let kept = edits.move_town(&w, keeps, at(keeps)).unwrap();
        let ended = edits.move_town(&w, ends, at(ends)).unwrap();
        assert!(kept != keeps && ended != ends);
        let now = settled(&w, &edits);
        let ids: Vec<u32> = now.alive.as_ref().unwrap().realms.provinces.iter().map(|p| p.id.0).collect();
        assert!(!ids.contains(&ended));
        if ids.contains(&kept) {
            assert_eq!(name_of(&now, Kind::Region, kept), name_of(&w, Kind::Region, keeps));
        }
    }

    /// Notes belong to things: they follow them, wait for them, and are in the gazetteer.
    #[test]
    fn notes_stay_with_their_things() {
        let mut w = peopled_world();
        let a = w.alive.clone().unwrap();
        let seat = a.realms.states[0].id.0;
        let town = a.society.settlements.iter().find(|t| t.id.0 == seat).unwrap();
        let river = a.nature.iter().find(|p| p.what.kind() == Kind::River).unwrap().id;
        let things = [(Kind::Settlement, seat, "Smells of fish."), (Kind::State, seat, "Proud."), (Kind::River, river, "Holy."), (Kind::People, a.realms.cultures[0].id.0, "Tall.")];
        let mut edits = w.params.alive.edits.clone();
        for (kind, id, text) in things {
            edits.write_note(&w, kind, id, &format!(" {text} \n"));
        }
        edits.write_note(&w, Kind::State, 1, "There is no such state.");
        assert_eq!(edits.notes.len(), 4);
        set_names(&mut w, &edits);
        assert!(things.iter().all(|&(kind, id, text)| note(&w, kind, id) == text));
        assert!(w.alive.as_ref().unwrap().names == a.names);
        let book = super::super::gazetteer(&w, super::super::Scope::World, 0.0).unwrap();
        assert!(things.iter().all(|t| book.contains(&format!("\"note\":\"{}\"", t.2))));
        // Changed, and taken away.
        edits.write_note(&w, Kind::State, seat, "Prouder.");
        edits.write_note(&w, Kind::People, things[3].1, "");
        assert_eq!((edits.notes.len(), edits.notes[1].text.as_str()), (3, "Prouder."));

        // The seat moves with its state, and the notes with both.
        let grid = society_grid();
        let free = |d: DVec3| edits.clone().move_town(&w, seat, d).is_ok_and(|id| id != seat);
        let to = grid.neighbors(grid.nearest_node(town.dir)).iter().map(|&n| grid.dir[n as usize]).find(|&d| free(d)).unwrap();
        let new = edits.move_town(&w, seat, to).unwrap();
        w.alive = settle_again(&w, &AliveParams { edits: edits.clone(), ..w.params.alive.clone() }, &|_| true);
        w.params.alive.edits = edits.clone();
        assert_eq!([Kind::Settlement, Kind::State].map(|k| note(&w, k, new)), ["Smells of fish.", "Prouder."]);
        // Without its state a note waits; that of a town taken away is gone with it.
        edits.set_state(&w, new, false);
        let now = settle_again(&w, &AliveParams { edits: edits.clone(), ..w.params.alive.clone() }, &|_| true).unwrap();
        let t = *now.society.settlements.iter().find(|t| t.id.0 == new).unwrap();
        (w.alive, w.params.alive.edits) = (Some(now), edits.clone());
        if w.alive.as_ref().unwrap().realms.states.iter().all(|s| s.seat.angle_between(t.dir) * 6371.0 > TOWN_REACH_KM) {
            assert_eq!(edits.waiting(&w).notes, [&edits.notes[1]]);
        }
        edits.remove_town(w.params.tectonics.seed, &t);
        assert!(edits.waiting(&w).notes.is_empty());
    }

    #[test]
    fn roads_by_hand_follow_their_towns() {
        let mut w = peopled_world();
        let a = w.alive.clone().unwrap();
        let town = |r: &rg_routes::Routes, e: u32| r.knots[e as usize].town;
        let joined = |a: &Alive, p: u32, q: u32| a.routes.roads.iter().find(|r| BTreeSet::from(r.ends.map(|e| town(&a.routes, e))) == BTreeSet::from([Some(p), Some(q)])).map(|r| r.class);
        let settle = |w: &mut World, edits: &AliveEdits| {
            w.alive = settle_again(w, &AliveParams { edits: edits.clone(), ..w.params.alive.clone() }, &|_| true);
            w.params.alive.edits = edits.clone();
        };
        let seats: BTreeSet<u32> = a.realms.states.iter().map(|s| s.id.0).collect();
        let (k, p, q) = a.routes.roads.iter().enumerate().find_map(|(k, r)| Some((k, town(&a.routes, r.ends[0])?, town(&a.routes, r.ends[1])?)).filter(|t| r.class == RoadClass::Side && !seats.contains(&t.1))).unwrap();
        let mut edits = AliveEdits::default();
        assert!(edits.build_road(&w, p, q, RoadClass::Trail).unwrap_err().contains("already"));
        assert!(edits.build_road(&w, p, p, RoadClass::Main).is_err() && edits.build_road(&w, p, 1, RoadClass::Main).is_err() && edits.remove_road(&w, 1 << 20).is_err());
        edits.remove_road(&w, k).unwrap();
        settle(&mut w, &edits);
        assert_eq!(joined(w.alive.as_ref().unwrap(), p, q), None);
        // One of its towns gets another id, and it is still gone. Then it is built again.
        let from = a.society.settlements.iter().find(|t| t.id.0 == p).unwrap().dir;
        let grid = society_grid();
        let to = grid.neighbors(grid.nearest_node(from)).iter().map(|&n| grid.dir[n as usize]).find(|&d| edits.clone().move_town(&w, p, d).is_ok_and(|id| id != p)).unwrap();
        let p = edits.move_town(&w, p, to).unwrap();
        settle(&mut w, &edits);
        assert_eq!(joined(w.alive.as_ref().unwrap(), p, q), None);
        edits.build_road(&w, p, q, RoadClass::Main).unwrap();
        assert!(edits.build_road(&w, p, q, RoadClass::Main).unwrap_err().contains("already"));
        settle(&mut w, &edits);
        // There may be a fork on the way.
        let routes = &w.alive.as_ref().unwrap().routes;
        let travel = Travel::new(routes);
        let way = travel.from_town(p, By::Land, |t, _| t == q).pop().unwrap();
        assert!(way.to == q && way.legs.iter().all(|l| matches!(l, Leg::Road(k, _) if travel.road(*k).class == RoadClass::Main)));
        assert!(edits.waiting(&w).roads.is_empty());
        // Towns that no way joins: the road waits.
        let networks = Travel::networks(&w.alive.as_ref().unwrap().routes);
        let knots = &w.alive.as_ref().unwrap().routes.knots;
        let here = knots.iter().position(|k| k.town == Some(p)).unwrap();
        let over_there = knots.iter().zip(&networks).find(|(k, n)| k.town.is_some() && **n != networks[here]).unwrap().0.town.unwrap();
        edits.build_road(&w, p, over_there, RoadClass::Main).unwrap();
        assert_eq!(edits.waiting(&w).roads.len(), 1);
        assert!(!edits.same_places(&w.params.alive.edits) && edits.same_towns(&w.params.alive.edits));
    }
}
