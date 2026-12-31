//! The author's own map looks (`docs/design/map-looks.md`): each is a file in
//! `~/RealmGenesis/looks/`, so they serve in every world and can be handed on. A map keeps its
//! whole look, whatever happens to the file.

use crate::app::RealmApp;
use rg_pipeline::looks::own::free_name;
use rg_pipeline::looks::{Look, OwnLook};
use std::path::PathBuf;

struct Kept {
    /// Set by the first writing. The name of the file stays when the look gets another one.
    file: Option<PathBuf>,
    own: OwnLook,
    /// As it is in the file.
    written: Option<OwnLook>,
}

#[derive(Default)]
pub struct MyLooks {
    all: Vec<Kept>,
    loaded: bool,
    /// The look that is being changed.
    open: Option<usize>,
    /// It after the last finished change, and before each of them.
    settled: Option<Look>,
    undo: Vec<Look>,
    redo: Vec<Look>,
    /// One that was just deleted.
    removed: Option<OwnLook>,
    /// A file couldn't be written: the next try is then.
    again_s: f64,
}

impl MyLooks {
    pub fn all(&self) -> impl Iterator<Item = &Look> {
        self.all.iter().map(|k| &k.own.look)
    }

    /// The look that is being changed.
    pub fn open(&self) -> Option<&OwnLook> {
        Some(&self.all.get(self.open?)?.own)
    }

    /// It as it was before the change in hand: colors move from there.
    pub fn settled(&self) -> Option<&Look> {
        self.settled.as_ref()
    }

    pub fn removed(&self) -> Option<&str> {
        self.removed.as_ref().map(|r| r.look.name.as_str())
    }

    pub fn can_step(&self, back: bool) -> bool {
        !if back { &self.undo } else { &self.redo }.is_empty()
    }

    /// What was changed since the last finished change becomes a step to undo.
    fn finish_step(&mut self) {
        let Some(now) = self.open().map(|o| o.look.clone()) else { return };
        if self.settled.as_ref() != Some(&now) {
            self.undo.extend(self.settled.replace(now));
            self.redo.clear();
        }
    }

    fn begin(&mut self, k: usize) {
        self.open = Some(k);
        self.settled = Some(self.all[k].own.look.clone());
        (self.undo, self.redo) = (Vec::new(), Vec::new());
    }

    /// All names but that of number `but`.
    fn names(&self, but: Option<usize>) -> Vec<String> {
        let own = self.all.iter().enumerate().filter(|(k, _)| Some(*k) != but).map(|(_, l)| l.own.look.name.clone());
        Look::built_in().into_iter().map(|l| l.name).chain(own).collect()
    }

    fn free_name(&self, name: &str, but: Option<usize>) -> String {
        let taken = self.names(but);
        free_name(name, &taken.iter().map(String::as_str).collect::<Vec<_>>())
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn folder() -> Result<PathBuf, String> {
    let dir = crate::documents::folder()?.join("looks");
    std::fs::create_dir_all(&dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    Ok(dir)
}

#[cfg(target_arch = "wasm32")]
fn folder() -> Result<PathBuf, String> {
    Err("there are no files in a browser".into())
}

/// Read the files, the first time somebody looks at them.
pub fn load(app: &mut RealmApp) {
    if std::mem::replace(&mut app.my_looks.loaded, true) {
        return;
    }
    let Ok(dir) = folder() else { return };
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir).into_iter().flatten().flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "json")).collect();
    files.sort();
    for file in files {
        match std::fs::read_to_string(&file).map_err(|e| e.to_string()).and_then(|t| OwnLook::from_text(&t)) {
            Ok(mut own) => {
                let written = Some(own.clone());
                own.look.name = app.my_looks.free_name(&own.look.name, None);
                app.my_looks.all.push(Kept { file: Some(file), own, written });
            }
            // It stays where it is: somebody may be able to mend it.
            Err(e) => app.log(format!("⚠ {}: {e}", file.display())),
        }
    }
}

/// A copy of the chosen look, to be changed.
pub fn make_mine(app: &mut RealmApp) {
    let from = &app.finished_maps.wishes.look;
    let names = app.my_looks.names(None);
    let own = OwnLook::copy_of(from, &names.iter().map(String::as_str).collect::<Vec<_>>());
    app.finished_maps.wishes.look = own.look.clone();
    app.my_looks.all.push(Kept { file: None, own, written: None });
    app.my_looks.begin(app.my_looks.all.len() - 1);
}

/// Change this own look.
pub fn change(app: &mut RealmApp, name: &str) {
    if let Some(k) = app.my_looks.all.iter().position(|l| l.own.look.name == name) {
        app.finished_maps.wishes.look = app.my_looks.all[k].own.look.clone();
        app.my_looks.begin(k);
    }
}

/// The open look is this now. The next map wears it.
pub fn set(app: &mut RealmApp, look: Look) {
    let my = &mut app.my_looks;
    let Some(k) = my.open else { return };
    let Some(kept) = my.all.get_mut(k) else { return };
    kept.own.look = look.clone();
    app.finished_maps.wishes.look = look;
}

/// Undo or redo the last change of the open look.
pub fn step(app: &mut RealmApp, back: bool) {
    let my = &mut app.my_looks;
    my.finish_step();
    let (from, to) = if back { (&mut my.undo, &mut my.redo) } else { (&mut my.redo, &mut my.undo) };
    let Some(look) = from.pop() else { return };
    to.extend(my.settled.replace(look.clone()));
    set(app, look);
}

/// The open look is ready.
pub fn close(app: &mut RealmApp) {
    app.my_looks.finish_step();
    tidy_name(app);
    write(app);
    app.my_looks.open = None;
    app.my_looks.settled = None;
}

/// A look needs a name that no other has: maps are told apart by it.
fn tidy_name(app: &mut RealmApp) {
    let Some(own) = app.my_looks.open() else { return };
    let typed = if own.look.name.trim().is_empty() { &own.original.name } else { &own.look.name };
    let name = app.my_looks.free_name(typed, app.my_looks.open);
    if name != own.look.name {
        let look = Look { name, ..own.look.clone() };
        app.my_looks.settled = Some(look.clone());
        set(app, look);
    }
}

/// Delete the open look. Maps that wear it keep it. [`bring_back`] undoes it.
pub fn remove(app: &mut RealmApp) {
    let my = &mut app.my_looks;
    let Some(k) = my.open.take().filter(|&k| k < my.all.len()) else { return };
    let kept = my.all.remove(k);
    (my.settled, my.removed) = (None, Some(kept.own));
    if let Some(file) = kept.file
        && let Err(e) = std::fs::remove_file(&file)
    {
        app.log(format!("⚠ can't delete {}: {e}", file.display()));
    }
    if app.finished_maps.kept.is_none() {
        app.finished_maps.wishes.look = Look::parchment();
    }
}

pub fn bring_back(app: &mut RealmApp) {
    let Some(mut own) = app.my_looks.removed.take() else { return };
    own.look.name = app.my_looks.free_name(&own.look.name, None);
    app.finished_maps.wishes.look = own.look.clone();
    app.my_looks.all.push(Kept { file: None, own, written: None });
    write(app);
}

/// Once a frame.
pub fn poll(app: &mut RealmApp, ctx: &egui::Context) {
    // A name may still be in the making when the window closes.
    let closing = ctx.input(|i| i.viewport().close_requested());
    if closing || !ctx.egui_wants_keyboard_input() && !ctx.input(|i| i.pointer.any_down()) {
        app.my_looks.finish_step();
        if closing || crate::app::now_s() >= app.my_looks.again_s {
            write(app);
        }
    }
}

/// Bring the files up to date.
fn write(app: &mut RealmApp) {
    let mut told = None;
    for l in app.my_looks.all.iter_mut().filter(|l| l.written.as_ref() != Some(&l.own)) {
        let written = l.file.clone().map_or_else(|| folder().map(|dir| free_file(&dir, &l.own.look.name)), Ok).and_then(|file| {
            // In one go, so that a crash leaves the old one.
            let new = file.with_extension("new");
            std::fs::write(&new, l.own.to_text()).and_then(|()| std::fs::rename(&new, &file)).map_err(|e| format!("can't write {}: {e}", file.display()))?;
            Ok(file)
        });
        match written {
            Ok(file) => (l.file, l.written) = (Some(file), Some(l.own.clone())),
            Err(e) => told = Some(e),
        }
    }
    if let Some(e) = told {
        app.my_looks.again_s = crate::app::now_s() + 60.0;
        app.tell(Err(e));
    }
}

fn free_file(dir: &std::path::Path, name: &str) -> PathBuf {
    let clean: String = name.to_lowercase().chars().map(|c| if c.is_alphanumeric() { c } else { '-' }).collect();
    let first = dir.join(format!("{clean}.json"));
    let more = (2..).map(|n| dir.join(format!("{clean}-{n}.json")));
    std::iter::once(first).chain(more).find(|p| !p.exists()).expect("numbers don't run out")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn changes_can_be_undone() {
        let mut my = MyLooks { loaded: true, ..Default::default() };
        my.all.push(Kept { file: None, own: OwnLook::copy_of(&Look::ink(), &[]), written: None });
        my.begin(0);
        let first = my.all[0].own.look.clone();
        my.finish_step();
        assert!(!my.can_step(true), "nothing was changed");
        my.all[0].own.look.sea = [1, 2, 3];
        my.finish_step();
        assert!(my.can_step(true) && !my.can_step(false) && my.undo == [first]);
        assert_eq!(my.free_name("ink", None), "ink 2", "a built-in one has it");
        assert_eq!(my.free_name("My Ink", Some(0)), "My Ink");
    }
}
