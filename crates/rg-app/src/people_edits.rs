//! Changing the people of the shown world: names, notes, sounds, borders, states, towns, roads, and their undo
//! (alive-world.md §6). The world itself is changed by `rg_pipeline::alive`.
//!
//! Names, notes, relations, arms and armies change the world at once. Borders, states, towns and roads only change the settings
//! (`app.params.alive.edits`); then the people are settled again in the background and the world
//! catches up.

use crate::app::RealmApp;
use crate::commands::Command;
use rg_pipeline::World;
use glam::DVec3;
use rg_pipeline::alive::rg_realms::{Shape, StateId};
use rg_pipeline::alive::rg_settle::Settlement;
use rg_pipeline::alive::{self, AliveEdits, ArmyOf, BorderEdit, HandBorder, Landmark, LandmarkKind, Named, Relation, StateArms, StateArmy, Tongue};
use rg_pipeline::alive::rg_arms::Arms;
use rg_pipeline::alive::rg_names::{Kind, Preset};
use rg_pipeline::alive::rg_routes::RoadClass;
use rg_pipeline::geojson_in::{self, Choice, Found, Report};
use std::sync::Arc;

const MAX_ENTRIES: usize = 60;

/// Something that can be selected: a town, a state, a province (`Kind::Region`),
/// a landmark (`Landmark::key`), a culture (`Kind::People`), a river…
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Thing {
    pub kind: Kind,
    pub id: u32,
}

/// `key`: `Landmark::key`. These change the world at once.
#[derive(Clone, Debug)]
pub enum LandmarkEdit {
    Add { kind: LandmarkKind, at: DVec3 },
    Move { key: u32, to: DVec3 },
    Remove(u32),
}

/// `state`: `StateId`. These change the world at once.
#[derive(Clone, Debug)]
pub enum ArmyEdit {
    Add { state: u32, at: DVec3 },
    /// What is `None` stays. No men: it is gone.
    Change { state: u32, of: ArmyOf, at: Option<DVec3>, men: Option<u32> },
    /// All armies of the state as they would be without the user.
    Reset(u32),
}

/// An edit after which the people are settled again.
#[derive(Clone, Debug)]
pub enum PeopleEdit {
    Draw { what: BorderEdit, area: Shape },
    /// Take away everything painted and claimed in this world.
    ClearBorders,
    AddTown(DVec3),
    MoveTown { id: u32, to: DVec3 },
    /// The town stays as it is, whatever the settings do.
    KeepTown(u32),
    Population { id: u32, people: u32 },
    /// Back to what the generator does with it.
    ReleaseTown(u32),
    RemoveTown(u32),
    /// Found a state with this town as its seat, or dissolve the one it rules.
    State { id: u32, exists: bool },
    /// The same for a province within its state.
    Province { id: u32, exists: bool },
    /// Let a religion begin in this town, or end the one that did.
    Religion { id: u32, exists: bool },
    /// Between two towns.
    BuildRoad { from: u32, to: u32, class: RoadClass },
    /// Take a road away, up to the next town or fork (index into `Routes::roads`).
    RemoveRoad(usize),
}

/// The edits, and what the world was called with them.
#[derive(Clone)]
struct State {
    edits: AliveEdits,
    /// `None` when the world had no people.
    names: Option<Names>,
}

#[derive(Clone)]
struct Names {
    /// Which run of the generator they are from (`PeopleHistory::made`).
    made: u64,
    names: Vec<Named>,
    tongues: Vec<Tongue>,
    landmarks: Vec<Landmark>,
    relations: Vec<Relation>,
    arms: Vec<StateArms>,
    armies: Vec<StateArmy>,
}

/// Undo of people edits. The coast edits have their own (`history.rs`); every entry carries the
/// number of its edit (`history::next_edit`), so ⌘Z can take back the latest one of both.
#[derive(Default)]
pub struct PeopleHistory {
    undo: Vec<(u64, State)>,
    redo: Vec<(u64, State)>,
    /// Counts the times the people were made anew.
    made: u64,
    /// The newest edit of both histories.
    newest: u64,
}

impl PeopleHistory {
    pub fn undo_at(&self) -> Option<u64> {
        self.undo.last().map(|e| e.0)
    }

    pub fn redo_at(&self) -> Option<u64> {
        self.redo.last().map(|e| e.0)
    }

    /// The people of the world were made again: old entries keep their edits, not their names.
    pub fn made_anew(&mut self) {
        self.made += 1;
    }

    /// Another file was opened.
    pub fn clear(&mut self) {
        *self = Self { made: self.made + 1, newest: self.newest, ..Self::default() };
    }

    /// Call after every frame with the number of the latest coast edit: a new one ends the redo here.
    pub fn see_coast_edit(&mut self, at: Option<u64>) {
        if at.is_some_and(|at| at > self.newest) {
            self.newest = at.unwrap_or(0);
            self.redo.clear();
        }
    }

    /// `edits`: the current ones. The world may not have caught up with all of them.
    fn state(&self, w: &World, edits: &AliveEdits) -> State {
        let names = w.alive.as_ref().map(|a| Names { made: self.made, names: a.names.clone(), tongues: a.tongues.clone(), landmarks: a.landmarks.clone(), relations: a.relations.clone(), arms: a.arms.clone(), armies: a.armies.clone() });
        State { edits: edits.clone(), names }
    }

    /// One undo or redo. The names of the world follow at once; the caller settles the people
    /// again if the places differ.
    fn step(&mut self, w: &mut World, edits: &mut AliveEdits, redo: bool) {
        let now = self.state(w, edits);
        let (from, to) = if redo { (&mut self.redo, &mut self.undo) } else { (&mut self.undo, &mut self.redo) };
        let Some((at, s)) = from.pop() else { return };
        to.push((at, now));
        *edits = s.edits;
        match (s.names, &mut w.alive) {
            (Some(n), Some(a)) if n.made == self.made && w.params.alive.edits.same_places(edits) => {
                w.params.alive.edits = edits.clone();
                (a.names, a.tongues, a.landmarks, a.relations, a.arms, a.armies) = (n.names, n.tongues, n.landmarks, n.relations, n.arms, n.armies);
            }
            _ => alive::set_names(w, edits),
        }
    }

    /// Change names, notes, sounds, landmarks, relations, arms or armies. Returns whether anything changed.
    fn edit(&mut self, w: &mut World, edits: &mut AliveEdits, change: impl FnOnce(&mut World)) -> bool {
        alive::set_names(w, edits); // names that a waiting edit brought along
        let before = self.state(w, edits);
        change(w);
        let now = &w.params.alive.edits;
        if now.names == edits.names && now.sounds == edits.sounds && now.landmarks == edits.landmarks && now.notes == edits.notes && now.relations == edits.relations && now.arms == edits.arms && now.armies == edits.armies {
            return false;
        }
        (edits.names, edits.sounds, edits.landmarks) = (now.names.clone(), now.sounds.clone(), now.landmarks.clone());
        (edits.notes, edits.relations, edits.arms) = (now.notes.clone(), now.relations.clone(), now.arms.clone());
        edits.armies = now.armies.clone();
        self.remember(before);
        true
    }

    /// Change borders, states, towns or roads. Returns whether anything changed.
    fn edit_places(&mut self, w: &World, edits: &mut AliveEdits, change: impl FnOnce(&mut AliveEdits) -> Result<(), String>) -> Result<bool, String> {
        let mut new = edits.clone();
        change(&mut new)?;
        if new == *edits {
            return Ok(false);
        }
        self.remember(self.state(w, edits));
        *edits = new;
        Ok(true)
    }

    fn remember(&mut self, before: State) {
        self.remember_at(crate::history::next_edit(), before);
    }

    /// `at`: the number of this edit. If a coast edit has the same one, both are one step.
    fn remember_at(&mut self, at: u64, before: State) {
        self.newest = at;
        self.undo.push((self.newest, before));
        self.redo.clear();
        if self.undo.len() > MAX_ENTRIES {
            self.undo.remove(0);
        }
    }
}

/// What the next undo (or redo) would take: `Some(true)` = a people edit, `Some(false)` = a
/// coast edit.
pub fn next_step(app: &RealmApp, redo: bool) -> Option<bool> {
    let (people, coasts) = (&app.people_history, &app.coasts.history);
    if redo { next_redo(people.redo_at(), coasts.redo_at()) } else { next_undo(people.undo_at(), coasts.undo_at()) }
}

/// The latest edit is undone first.
fn next_undo(people: Option<u64>, coasts: Option<u64>) -> Option<bool> {
    people.max(coasts).map(|at| people == Some(at))
}

/// The earliest of the undone edits comes back first. All of them are alive: a new edit of
/// either kind clears both lists.
fn next_redo(people: Option<u64>, coasts: Option<u64>) -> Option<bool> {
    match (people, coasts) {
        (Some(p), Some(c)) => Some(p < c),
        (p, c) => p.or(c).map(|_| p.is_some()),
    }
}

/// Is the next step one of both kinds, made together by [`bring_in`]?
fn is_double(people: Option<u64>, coasts: Option<u64>) -> bool {
    people.is_some() && people == coasts
}

/// ⌘Z or ⇧⌘Z.
pub fn step(app: &mut RealmApp, redo: bool) {
    let (people, coasts) = (&app.people_history, &app.coasts.history);
    let double = if redo { is_double(people.redo_at(), coasts.redo_at()) } else { is_double(people.undo_at(), coasts.undo_at()) };
    if double && !app.generating() {
        crate::ui::coasts::history_step(app, redo);
    }
    match if double { Some(true) } else { next_step(app, redo) } {
        Some(false) => crate::ui::coasts::history_step(app, redo),
        Some(true) if app.generating() => app.log("A world is being generated; try again once that's done."),
        Some(true) => {
            app.finished_maps.forget_ground();
            let Some(w) = &mut app.world else { return };
            let edits = &mut app.params.alive.edits;
            app.people_history.step(Arc::make_mut(w), edits, redo);
            // Work in progress still has the old edits in hand: it starts again.
            if app.people_job.is_some() || !w.params.alive.edits.same_places(edits) {
                app.push(Command::UpdatePeople);
            }
            crate::ui::people::relabel(app);
        }
        None => {}
    }
}

/// A town was placed, moved or taken away and the world hasn't caught up: the ids on the screen
/// may be old ones. Towns, states and names can't be changed until it has.
pub fn catching_up(app: &RealmApp) -> bool {
    app.world.as_ref().is_some_and(|w| w.alive.is_some() && !w.params.alive.edits.same_towns(&app.params.alive.edits))
}

/// Say so, and see to it that the world does catch up. Returns whether the caller has to stop.
fn busy(app: &mut RealmApp) -> bool {
    if app.before.is_some() {
        refuse(app, "Another world is being made. Stop that first to change this one.".into());
        return true;
    }
    if app.generating() || !catching_up(app) {
        return false;
    }
    if app.people_job.is_none() {
        app.push(Command::UpdatePeople); // it was cancelled
    }
    refuse(app, "Still working out your last change. Try again in a moment.".into());
    true
}

fn refuse(app: &mut RealmApp, why: String) {
    app.status = why.clone();
    app.people.hand.refused = Some(why.clone());
    app.log(why);
}

pub fn apply(app: &mut RealmApp, c: Command) {
    if busy(app) {
        return;
    }
    app.finished_maps.forget_ground();
    let Some(w) = &mut app.world else { return };
    let w = Arc::make_mut(w);
    let (h, edits) = (&mut app.people_history, &mut app.params.alive.edits);
    let mut refused = None;
    let done = match c {
        Command::Rename { thing, text } => match alive::typed(&text) {
            Some(name) if w.alive.as_ref().and_then(|a| a.name(thing.kind, thing.id)).is_some_and(|n| n.text == name.text) => false,
            Some(name) => h.edit(w, edits, |w| alive::rename(w, thing.kind, thing.id, name)),
            None => h.edit(w, edits, |w| alive::unname(w, thing.kind, thing.id)),
        },
        Command::NewName(t) => match alive::another_name(w, t.kind, t.id) {
            Some(name) => h.edit(w, edits, |w| alive::rename(w, t.kind, t.id, name)),
            None => false,
        },
        Command::SetSound { culture, sound } => {
            let preset = sound.and_then(|s| Preset::ALL.into_iter().find(|p| p.name() == s));
            h.edit(w, edits, |w| alive::set_sound(w, culture, preset))
        }
        Command::WriteNote { thing, text } => h.edit(w, edits, |w| {
            let mut edits = w.params.alive.edits.clone();
            edits.write_note(w, thing.kind, thing.id, &text);
            alive::set_names(w, &edits);
        }),
        Command::SetRelation { states, stance } => h.edit(w, edits, |w| {
            let mut edits = w.params.alive.edits.clone();
            match edits.set_relation(w, states.map(StateId), stance) {
                Ok(()) => alive::set_names(w, &edits),
                Err(why) => refused = Some(why),
            }
        }),
        Command::SetArms { state, arms } => h.edit(w, edits, |w| refused = set_arms(w, StateId(state), arms, false).err()),
        Command::SetBuildings { town, state, style } => h.edit(w, edits, |w| {
            let mut edits = w.params.alive.edits.clone();
            match edits.set_buildings(w, town, state, style) {
                Ok(()) => alive::set_names(w, &edits),
                Err(why) => refused = Some(why),
            }
        }),
        Command::EditArmy(e) => {
            let moved = !matches!(e, ArmyEdit::Change { at: None, .. } | ArmyEdit::Reset(_));
            let done = h.edit(w, edits, |w| refused = edit_army(w, e).err());
            if done && moved {
                crate::ui::people_tools::take(app, None);
            }
            done
        }
        Command::NewArms(state) => {
            app.people.arms_tried += 1;
            let (seed, radius_km) = (w.params.tectonics.seed, w.params.tectonics.radius_m / 1000.0);
            let state = StateId(state);
            match w.alive.as_ref().and_then(|a| a.other_arms(seed, radius_km, state, app.people.arms_tried)) {
                Some(arms) => h.edit(w, edits, |w| refused = set_arms(w, state, Some(arms), true).err()),
                None => false,
            }
        }
        _ => false,
    };
    if let Some(why) = refused {
        refuse(app, why);
    }
    if done {
        app.coasts.history.end_redo();
    }
    crate::ui::people::relabel(app); // also when nothing changed: the card's text field shows the name again
}

fn set_arms(w: &mut World, state: StateId, arms: Option<Arms>, drawn: bool) -> Result<(), String> {
    let mut edits = w.params.alive.edits.clone();
    edits.set_arms(w, state, arms, drawn)?;
    alive::set_names(w, &edits);
    Ok(())
}

/// Men in an army just raised: a tenth of the state's soldiers, or this many.
const NEW_ARMY: u32 = 1000;

fn edit_army(w: &mut World, e: ArmyEdit) -> Result<(), String> {
    let mut edits = w.params.alive.edits.clone();
    match e {
        ArmyEdit::Add { state, at } => {
            let all = w.alive.as_ref().and_then(|a| a.army(StateId(state))).map_or(0, |x| x.soldiers());
            edits.add_army(w, StateId(state), at, (all / 1000 * 100).max(NEW_ARMY))?;
        }
        ArmyEdit::Change { state, of, at, men } => edits.change_army(w, StateId(state), of, at, men)?,
        ArmyEdit::Reset(state) => edits.reset_armies(w, StateId(state)),
    }
    alive::set_names(w, &edits);
    Ok(())
}

/// Everything that was chosen from a GeoJSON file, as one step for undo: it can change the ground
/// and the people. The error is a sentence for the user.
pub fn bring_in(app: &mut RealmApp, found: &Found, choice: Choice) -> Result<Report, String> {
    if app.generating() {
        return Err("A world is being generated. Try again once that's done.".into());
    }
    if busy(app) {
        return Err(app.status.clone());
    }
    let Some(w) = app.world.clone() else { return Err("Make or open a world first.".into()) };
    let mut new = app.params.clone();
    let report = geojson_in::bring_in(found, choice, &mut new, Some(&w))?;
    let before = app.people_history.state(&w, &app.params.alive.edits);
    let coasts = &mut app.coasts.history;
    let mut at = None;
    if report.ground {
        coasts.checkpoint(&app.params.tectonics.conditioning, &app.coasts.file_name);
        at = coasts.undo_at();
    }
    let people = new.alive.edits != app.params.alive.edits;
    if people {
        app.people_history.remember_at(at.unwrap_or_else(crate::history::next_edit), before);
        if !report.ground {
            coasts.end_redo();
        }
    }
    let layers = |p: &rg_pipeline::WorldParams| p.tectonics.conditioning.masks.len();
    let land = layers(&new) > layers(&app.params);
    app.params = new;
    app.finished_maps.forget_ground();
    if land {
        crate::ui::coasts::show_last_layer(app);
    }
    if report.ground {
        app.push(Command::Regenerate);
    } else if people {
        app.push(Command::UpdatePeople);
    }
    Ok(report)
}

/// Landmarks need nobody to be settled again.
pub fn edit_landmark(app: &mut RealmApp, e: LandmarkEdit) {
    if app.generating() {
        return refuse(app, "A world is being generated. Try again once that's done.".into());
    }
    if busy(app) {
        return;
    }
    app.finished_maps.forget_ground();
    let Some(w) = &mut app.world else { return };
    let mut result = Ok(None);
    let done = app.people_history.edit(Arc::make_mut(w), &mut app.params.alive.edits, |w| {
        let mut edits = w.params.alive.edits.clone();
        result = match &e {
            LandmarkEdit::Add { kind, at } => edits.add_landmark(w, *kind, *at).map(Some),
            LandmarkEdit::Move { key, to } => edits.move_landmark(w, *key, *to).map(Some),
            LandmarkEdit::Remove(key) => {
                edits.remove_landmark(w, *key);
                Ok(None)
            }
        };
        if result.is_ok() {
            alive::set_names(w, &edits);
        }
    });
    match result {
        Err(why) => return refuse(app, why),
        Ok(Some(id)) => app.people.selected = Some(Thing { kind: Kind::Landmark, id }),
        Ok(None) => {}
    }
    if done {
        app.coasts.history.end_redo();
        if matches!(app.people.tool, Some(crate::ui::people_tools::Tool::Landmark { .. })) {
            crate::ui::people_tools::take(app, None);
        }
    }
    crate::ui::people::relabel(app);
}

/// Borders, states, towns and roads.
pub fn edit(app: &mut RealmApp, e: PeopleEdit) {
    if app.generating() {
        return refuse(app, "A world is being generated. Try again once that's done.".into());
    }
    if busy(app) {
        return;
    }
    let Some(w) = &app.world else { return };
    let Some(a) = &w.alive else { return };
    let seed = w.params.tectonics.seed;
    let town = |id: u32| -> Result<&Settlement, String> { a.society.settlements.iter().find(|t| t.id.0 == id).ok_or("That town isn't there any more.".into()) };
    let mut select = None;
    let done = app.people_history.edit_places(w, &mut app.params.alive.edits, |edits| {
        match e {
            PeopleEdit::Draw { what, area } => edits.borders.push(HandBorder { seed, what, area }),
            PeopleEdit::ClearBorders => edits.borders.retain(|b| b.seed != seed),
            PeopleEdit::AddTown(d) => select = Some(edits.add_town(w, d)?),
            PeopleEdit::MoveTown { id, to } => select = Some(edits.move_town(w, id, to)?),
            PeopleEdit::KeepTown(id) => {
                let t = town(id)?;
                edits.keep_town(seed, t).population = Some(t.population);
            }
            PeopleEdit::Population { id, people } => edits.keep_town(seed, town(id)?).population = Some(people),
            PeopleEdit::ReleaseTown(id) => select = Some(edits.release_town(w, id)?),
            PeopleEdit::RemoveTown(id) => edits.remove_town(seed, town(id)?),
            PeopleEdit::State { id, exists } => {
                town(id)?;
                edits.set_state(w, id, exists);
            }
            PeopleEdit::Province { id, exists } => edits.set_province(w, id, exists),
            PeopleEdit::Religion { id, exists } => {
                town(id)?;
                edits.set_religion(w, id, exists);
            }
            PeopleEdit::BuildRoad { from, to, class } => edits.build_road(w, from, to, class)?,
            PeopleEdit::RemoveRoad(road) => edits.remove_road(w, road)?,
        }
        Ok(())
    });
    match done {
        Ok(true) => {
            app.coasts.history.end_redo();
            if let Some(id) = select {
                // Its card opens when the people are settled.
                app.people.select_next = Some(Thing { kind: Kind::Settlement, id });
            }
            if matches!(app.people.tool, Some(crate::ui::people_tools::Tool::Town { .. })) {
                crate::ui::people_tools::take(app, None);
            }
            app.push(Command::UpdatePeople);
        }
        Ok(false) => {}
        Err(why) => refuse(app, why),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_undo_for_two_kinds_of_edits() {
        // Edits: coast 1, name 2, coast 3.
        assert_eq!(next_undo(Some(2), Some(3)), Some(false));
        assert_eq!(next_undo(Some(2), Some(1)), Some(true));
        // All undone: they come back in the order they were made.
        assert_eq!(next_redo(Some(2), Some(1)), Some(false));
        assert_eq!(next_redo(Some(2), Some(3)), Some(true));
        assert_eq!(next_redo(None, Some(3)), Some(false));
        assert_eq!((next_undo(None, None), next_redo(None, None)), (None, None));
        // Made together: taken back together.
        assert!(is_double(Some(4), Some(4)) && !is_double(Some(4), Some(3)) && !is_double(None, None));
    }

    fn hand(id: u64) -> alive::HandName {
        alive::HandName { seed: 1, kind: "Settlement".into(), id, text: "X".into(), ascii: "X".into(), say: String::new(), gloss: None }
    }

    #[test]
    fn undo_works_without_people_and_new_coast_edits_end_the_redo() {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.res = 16;
        p.erosion.enabled = false; // nobody can live here
        let mut w = rg_pipeline::generate(&p);
        let (mut h, mut edits) = (PeopleHistory::default(), AliveEdits::default());
        let name = |id| move |w: &mut World| w.params.alive.edits.names.push(hand(id));
        assert!(!h.edit(&mut w, &mut edits, |_| ()));
        assert!(h.edit(&mut w, &mut edits, name(1)));
        assert!(h.edit(&mut w, &mut edits, name(2)));
        h.step(&mut w, &mut edits, false);
        assert!(edits.names.len() == 1 && w.params.alive.edits == edits);
        h.step(&mut w, &mut edits, false);
        assert!(edits.names.is_empty() && w.params.alive.edits == edits && h.undo_at().is_none());
        // An old coast edit changes nothing, a new one ends the redo.
        h.see_coast_edit(Some(h.newest - 1));
        assert!(h.redo_at().is_some());
        h.see_coast_edit(Some(crate::history::next_edit()));
        assert!(h.redo_at().is_none());
    }

    /// Borders wait for the people to be settled again; names don't. Undo keeps the two apart.
    #[test]
    fn names_and_borders_share_one_undo() {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.res = 16;
        p.erosion.enabled = false;
        let mut w = rg_pipeline::generate(&p);
        let (mut h, mut edits) = (PeopleHistory::default(), AliveEdits::default());
        let stroke = HandBorder { seed: 1, what: BorderEdit::State(alive::rg_realms::To::Nobody), area: Shape::Brush { path: vec![DVec3::X], radius_rad: 0.1 } };
        assert_eq!(h.edit_places(&w, &mut edits, |e| { e.borders.push(stroke.clone()); Ok(()) }), Ok(true));
        assert_eq!(h.edit_places(&w, &mut edits, |_| Ok(())), Ok(false));
        assert_eq!(h.edit_places(&w, &mut edits, |e| { e.borders.clear(); Err("no".into()) }), Err("no".into()));
        assert!(edits.borders.len() == 1 && w.params.alive.edits.borders.is_empty());
        // The world hasn't caught up: a new name doesn't lose the stroke.
        assert!(h.edit(&mut w, &mut edits, |w| w.params.alive.edits.names.push(hand(1))));
        assert!(edits.borders.len() == 1 && edits.names.len() == 1);
        h.step(&mut w, &mut edits, false);
        assert!(edits.borders.len() == 1 && edits.names.is_empty() && w.params.alive.edits.names.is_empty());
        h.step(&mut w, &mut edits, false);
        assert!(edits == AliveEdits::default());
        h.step(&mut w, &mut edits, true);
        h.step(&mut w, &mut edits, true);
        assert!(edits.borders.len() == 1 && edits.names.len() == 1 && w.params.alive.edits.names.len() == 1);
    }
}
