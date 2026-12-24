//! Changing the people of the shown world: names, sounds, settings, and their undo
//! (alive-world.md §6). The world itself is changed by `rg_pipeline::alive`.

use crate::app::RealmApp;
use crate::commands::Command;
use rg_pipeline::World;
use rg_pipeline::alive::{self, AliveEdits, Named, Tongue};
use rg_pipeline::alive::rg_names::{Kind, Preset};
use std::sync::Arc;

const MAX_ENTRIES: usize = 60;

/// Something that can be selected: a town, a state, a culture (`Kind::People`), a river…
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Thing {
    pub kind: Kind,
    pub id: u32,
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

    fn state(&self, w: &World) -> State {
        let names = w.alive.as_ref().map(|a| Names { made: self.made, names: a.names.clone(), tongues: a.tongues.clone() });
        State { edits: w.params.alive.edits.clone(), names }
    }

    fn step(&mut self, w: &mut World, redo: bool) {
        let now = self.state(w);
        let (from, to) = if redo { (&mut self.redo, &mut self.undo) } else { (&mut self.undo, &mut self.redo) };
        let Some((at, s)) = from.pop() else { return };
        to.push((at, now));
        match (s.names, &mut w.alive) {
            (Some(n), Some(a)) if n.made == self.made => {
                w.params.alive.edits = s.edits;
                (a.names, a.tongues) = (n.names, n.tongues);
            }
            _ => alive::set_edits(w, s.edits),
        }
    }

    /// Returns whether anything changed.
    fn edit(&mut self, w: &mut World, change: impl FnOnce(&mut World)) -> bool {
        let before = self.state(w);
        change(w);
        if w.params.alive.edits == before.edits {
            return false;
        }
        self.newest = crate::history::next_edit();
        self.undo.push((self.newest, before));
        self.redo.clear();
        if self.undo.len() > MAX_ENTRIES {
            self.undo.remove(0);
        }
        true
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

/// ⌘Z or ⇧⌘Z.
pub fn step(app: &mut RealmApp, redo: bool) {
    match next_step(app, redo) {
        Some(false) => crate::ui::coasts::history_step(app, redo),
        Some(true) if busy(app) => {}
        Some(true) => {
            if let Some(w) = &mut app.world {
                app.people_history.step(Arc::make_mut(w), redo);
            }
            changed(app);
        }
        None => {}
    }
}

/// While the people are being made again, their names can't be changed.
fn busy(app: &mut RealmApp) -> bool {
    let busy = app.people_job.is_some();
    if busy {
        app.log("The people are being settled again; try once that's done.");
    }
    busy
}

fn changed(app: &mut RealmApp) {
    if let Some(w) = &app.world {
        app.params.alive.edits = w.params.alive.edits.clone();
    }
    crate::ui::people::relabel(app);
}

pub fn apply(app: &mut RealmApp, c: Command) {
    if busy(app) {
        return;
    }
    let Some(w) = &mut app.world else { return };
    let w = Arc::make_mut(w);
    let h = &mut app.people_history;
    let done = match c {
        Command::Rename { thing, text } => match alive::typed(&text) {
            Some(name) if w.alive.as_ref().and_then(|a| a.name(thing.kind, thing.id)).is_some_and(|n| n.text == name.text) => false,
            Some(name) => h.edit(w, |w| alive::rename(w, thing.kind, thing.id, name)),
            None => h.edit(w, |w| alive::unname(w, thing.kind, thing.id)),
        },
        Command::NewName(t) => match alive::another_name(w, t.kind, t.id) {
            Some(name) => h.edit(w, |w| alive::rename(w, t.kind, t.id, name)),
            None => false,
        },
        Command::SetSound { culture, sound } => {
            let preset = sound.and_then(|s| Preset::ALL.into_iter().find(|p| p.name() == s));
            h.edit(w, |w| alive::set_sound(w, culture, preset))
        }
        _ => false,
    };
    if done {
        app.coasts.history.end_redo();
    }
    changed(app); // also when nothing did: the card's text field shows the name again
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
        let mut h = PeopleHistory::default();
        assert!(!h.edit(&mut w, |_| ()));
        assert!(h.edit(&mut w, |w| w.params.alive.edits.names.push(hand(1))));
        assert!(h.edit(&mut w, |w| w.params.alive.edits.names.push(hand(2))));
        h.step(&mut w, false);
        assert_eq!(w.params.alive.edits.names.len(), 1);
        h.step(&mut w, false);
        assert!(w.params.alive.edits.names.is_empty() && h.undo_at().is_none());
        // An old coast edit changes nothing, a new one ends the redo.
        h.see_coast_edit(Some(h.newest - 1));
        assert!(h.redo_at().is_some());
        h.see_coast_edit(Some(crate::history::next_edit()));
        assert!(h.redo_at().is_none());
    }
}
