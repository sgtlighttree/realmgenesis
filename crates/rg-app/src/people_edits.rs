//! Changing the people of the shown world: names, sounds, settings, and their undo
//! (alive-world.md §6). The world itself is changed by `rg_pipeline::alive`.

use crate::app::RealmApp;
use crate::commands::Command;
use rg_pipeline::World;
use rg_pipeline::alive::{self, AliveEdits, Named, Tongue};
use rg_pipeline::alive::rg_names::{Kind, Preset};
use std::sync::Arc;

const MAX_ENTRIES: usize = 60;

/// Something that can be selected: a town, a state or a culture (`Kind::People`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Thing {
    pub kind: Kind,
    pub id: u32,
}

/// Everything an edit here can change.
#[derive(Clone)]
struct State {
    /// Which run of the generator the names are from (`PeopleHistory::made`).
    made: u64,
    edits: AliveEdits,
    names: Vec<Named>,
    tongues: Vec<Tongue>,
}

/// Undo of people edits. The coast edits have their own (`history.rs`); every entry carries the
/// time of its edit (`history::next_edit`), so ⌘Z can take back the latest one of both.
#[derive(Default)]
pub struct PeopleHistory {
    undo: Vec<(u64, State)>,
    redo: Vec<(u64, State)>,
    /// Counts the times the people were made anew.
    made: u64,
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
        *self = Self { made: self.made + 1, ..Self::default() };
    }

    fn state(&self, w: &World) -> Option<State> {
        let a = w.alive.as_ref()?;
        Some(State { made: self.made, edits: w.params.alive.edits.clone(), names: a.names.clone(), tongues: a.tongues.clone() })
    }

    fn put_back(&self, w: &mut World, s: State) {
        w.params.alive.edits = s.edits;
        if s.made != self.made {
            alive::names_again(w);
        } else if let Some(a) = &mut w.alive {
            (a.names, a.tongues) = (s.names, s.tongues);
        }
    }

    fn step(&mut self, w: &mut World, redo: bool) -> bool {
        let Some(now) = self.state(w) else { return false };
        let (from, to) = if redo { (&mut self.redo, &mut self.undo) } else { (&mut self.undo, &mut self.redo) };
        let Some((at, s)) = from.pop() else { return false };
        to.push((at, now));
        self.put_back(w, s);
        true
    }

    fn edit(&mut self, w: &mut World, change: impl FnOnce(&mut World)) -> bool {
        let Some(before) = self.state(w) else { return false };
        change(w);
        if w.params.alive.edits == before.edits {
            return false;
        }
        self.undo.push((crate::history::next_edit(), before));
        self.redo.clear();
        if self.undo.len() > MAX_ENTRIES {
            self.undo.remove(0);
        }
        true
    }
}

/// What the next undo (or redo) would take: `Some(true)` = a people edit, `Some(false)` = a
/// coast edit. The latest edit is undone first and the earliest undone one is redone first. A
/// redo older than the latest edit is dead: something new was done since.
pub fn next_step(app: &RealmApp, redo: bool) -> Option<bool> {
    next_of(
        redo,
        (app.people_history.undo_at(), app.people_history.redo_at()),
        (app.coasts.history.undo_at(), app.coasts.history.redo_at()),
    )
}

/// `(latest undo, next redo)` of the people and of the coasts.
fn next_of(redo: bool, people: (Option<u64>, Option<u64>), coasts: (Option<u64>, Option<u64>)) -> Option<bool> {
    let latest = people.0.max(coasts.0);
    if !redo {
        return latest.map(|_| people.0 == latest);
    }
    let alive = |at: Option<u64>| at.filter(|&at| latest.is_none_or(|l| at > l));
    match (alive(people.1), alive(coasts.1)) {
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
        changed(app);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_undo_for_two_kinds_of_edits() {
        // Edits: coast 1, name 2, coast 3.
        assert_eq!(next_of(false, (Some(2), None), (Some(3), None)), Some(false));
        // After undoing 3: name 2 is next to undo, coast 3 to redo.
        assert_eq!(next_of(false, (Some(2), None), (Some(1), Some(3))), Some(true));
        assert_eq!(next_of(true, (Some(2), None), (Some(1), Some(3))), Some(false));
        // After undoing 2 as well: 2 comes back before 3.
        assert_eq!(next_of(true, (None, Some(2)), (Some(1), Some(3))), Some(true));
        // A new coast edit 4 ends the redo of the name.
        assert_eq!(next_of(true, (None, Some(2)), (Some(4), None)), None);
        assert_eq!(next_of(false, (None, None), (None, None)), None);
    }
}
