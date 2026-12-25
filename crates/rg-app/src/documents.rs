//! The world as a file: which file it is, saving, opening, and the question before work by hand
//! would be lost. Native only: the web preview can't write files.

use crate::app::RealmApp;
use crate::commands::Open;
use rg_pipeline::World;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

pub const EXTENSION: &str = "rgworld";

/// What someone makes by hand or sets, as opposed to what the seed gives.
#[derive(Clone, Default, PartialEq)]
struct Work {
    coasts: rg_pipeline::mask::Conditioning,
    planet: rg_pipeline::PlanetParams,
    people: rg_pipeline::alive::AliveParams,
    close_ups: Vec<u32>,
}

impl Work {
    fn of(params: &rg_pipeline::WorldParams, world: Option<&World>) -> Self {
        Work {
            coasts: params.tectonics.conditioning.clone(),
            planet: params.planet,
            people: params.alive.clone(),
            close_ups: world.map_or(Vec::new(), |w| w.close_ups.iter().map(|c| c.id).collect()),
        }
    }
}

/// What to do once the question is answered.
#[derive(Clone)]
enum Next {
    Quit,
    Open(Open),
}

#[derive(Default)]
pub struct Document {
    /// Where the shown world was opened from or saved to. `None`: not yet in a file.
    pub path: Option<PathBuf>,
    /// The work that is in that file (or in none, right after the start).
    saved: Work,
    asking: Option<Next>,
    /// The question has been answered: the window may close.
    leave: bool,
}

impl Document {
    /// A new world was made. With another seed it is another world, and doesn't go into the
    /// old one's file.
    pub fn new_world(&mut self, seed_before: Option<u64>, seed: u64) {
        if seed_before != Some(seed) {
            self.path = None;
        }
    }
}

/// Is there work that no file has?
fn unsaved(app: &RealmApp) -> bool {
    Work::of(&app.params, app.world.as_deref()) != app.document.saved
}

/// The folder for worlds, made if it isn't there.
pub fn folder() -> Result<PathBuf, String> {
    let home = std::env::var_os("HOME").or_else(|| std::env::var_os("USERPROFILE")).ok_or("can't find the home folder")?;
    let dir = PathBuf::from(home).join("RealmGenesis");
    fs::create_dir_all(&dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    Ok(dir)
}

/// `world-12.rgworld`, or `world-12-2.rgworld` if another world with this seed is there already.
fn free_path(dir: &Path, seed: u64) -> PathBuf {
    let first = dir.join(format!("world-{seed}.{EXTENSION}"));
    let more = (2..).map(|n| dir.join(format!("world-{seed}-{n}.{EXTENSION}")));
    std::iter::once(first).chain(more).find(|p| !p.exists()).expect("numbers don't run out")
}

/// Save into the world's own file; a world without one gets a new file, never another world's.
pub fn save(app: &mut RealmApp) -> Result<String, String> {
    let seed = app.world.as_ref().ok_or("nothing to save yet")?.params.tectonics.seed;
    let path = match &app.document.path {
        Some(p) => p.clone(),
        None => free_path(&folder()?, seed),
    };
    save_to(app, path)
}

/// Ask for a name and save there.
pub fn save_as(app: &mut RealmApp) -> Result<String, String> {
    let seed = app.world.as_ref().ok_or("nothing to save yet")?.params.tectonics.seed;
    let now = match &app.document.path {
        Some(p) => p.clone(),
        None => free_path(&folder()?, seed),
    };
    let name = now.file_name().unwrap_or_default().to_string_lossy().into_owned();
    let picked = dialog().set_directory(now.parent().unwrap_or(Path::new("."))).set_file_name(name).save_file();
    let Some(path) = picked else { return Ok("Not saved".into()) };
    // The dialog asked about overwriting this name, so the extension is only added to one without.
    save_to(app, if path.extension().is_none() { path.with_extension(EXTENSION) } else { path })
}

fn dialog() -> rfd::FileDialog {
    rfd::FileDialog::new().add_filter("RealmGenesis world", &[EXTENSION])
}

fn save_to(app: &mut RealmApp, path: PathBuf) -> Result<String, String> {
    let world = app.world.as_ref().ok_or("nothing to save yet")?;
    // Edits that the people haven't followed yet go into the file too. Loading works them out.
    let waiting = world.alive.is_some() && world.params.tectonics.seed == app.params.tectonics.seed && !world.params.alive.edits.same_places(&app.params.alive.edits);
    let with_edits = waiting.then(|| {
        let mut w = World::clone(world);
        w.params.alive = app.params.alive.clone();
        if let Some(a) = &mut w.alive {
            a.behind = true;
        }
        w
    });
    let world = with_edits.as_ref().unwrap_or(world);
    write(world, &path)?;
    app.document.saved = Work::of(&world.params, Some(world));
    let note = if waiting { ". Your last edits are in it; the app finishes them when it opens the file" } else { "" };
    let done = format!("Saved {}{note}", path.display());
    app.document.path = Some(path);
    Ok(done)
}

/// Into a file beside it first, so that a crash or a full disk can't destroy the last good save.
fn write(world: &World, path: &Path) -> Result<(), String> {
    let unfinished = path.with_extension("rgworld-unfinished");
    let mut file = std::io::BufWriter::new(fs::File::create(&unfinished).map_err(|e| format!("can't write {}: {e}", unfinished.display()))?);
    let written = rg_pipeline::file::to_file(world).write_to(&mut file).map_err(|e| e.to_string());
    let written = written.and_then(|()| file.into_inner().map_err(|e| e.to_string())).and_then(|f| f.sync_all().map_err(|e| e.to_string()));
    written.and_then(|()| fs::rename(&unfinished, path).map_err(|e| e.to_string())).map_err(|e| {
        let _ = fs::remove_file(&unfinished);
        format!("not saved: {e}")
    })
}

/// Open a world, after a question if that would lose work.
pub fn open(app: &mut RealmApp, which: Open, rs: &egui_wgpu::RenderState) -> Result<String, String> {
    if unsaved(app) {
        app.document.asking = Some(Next::Open(which));
        return Ok(String::new());
    }
    open_now(app, which, rs)
}

fn open_now(app: &mut RealmApp, which: Open, rs: &egui_wgpu::RenderState) -> Result<String, String> {
    let path = match which {
        Open::File(p) => p,
        Open::Ask => match dialog().set_directory(folder()?).pick_file() {
            Some(p) => p,
            None => return Ok(String::new()),
        },
        Open::Latest => {
            let dir = folder()?;
            let worlds = fs::read_dir(&dir).map_err(|e| e.to_string())?.filter_map(|e| e.ok()).filter(|e| e.path().extension().is_some_and(|x| x == EXTENSION));
            worlds.max_by_key(|e| e.metadata().and_then(|m| m.modified()).ok()).ok_or(format!("no worlds in {}", dir.display()))?.path()
        }
    };
    let file = fs::File::open(&path).map_err(|e| format!("can't open {}: {e}", path.display()))?;
    let read = rg_world::WorldFile::read_from(std::io::BufReader::new(file)).map_err(|e| e.to_string());
    let world = read.and_then(|f| rg_pipeline::file::from_file(&f)).map_err(|e| format!("can't open {}: {e}", path.display()))?;
    app.params = world.params.clone();
    app.document = Document { saved: Work::of(&world.params, Some(&world)), path: Some(path.clone()), ..Default::default() };
    app.world = Some(Arc::new(world));
    app.people_job = None;
    app.people_history.clear();
    app.coasts.opened(&app.params.tectonics.conditioning);
    app.after_world_changed(rs, true);
    // Saved before the people had followed the last edits.
    let edits = &app.params.alive.edits;
    let unfinished = |w: &World| w.alive.as_ref().is_some_and(|a| a.behind) && !edits.same_places(&Default::default());
    if app.world.as_ref().is_some_and(|w| unfinished(w)) {
        app.push(crate::commands::Command::UpdatePeople);
    }
    Ok(format!("Opened {}", path.display()))
}

/// The question before work is lost, on top of everything. Call once a frame.
pub fn ask(app: &mut RealmApp, ctx: &egui::Context, rs: &egui_wgpu::RenderState) {
    if ctx.input(|i| i.viewport().close_requested()) && !app.document.leave && unsaved(app) {
        ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
        app.document.asking = Some(Next::Quit);
    }
    let Some(next) = app.document.asking.clone() else { return };
    let not_in_world = app.world.as_ref().is_none_or(|w| w.params.tectonics.conditioning != app.params.tectonics.conditioning);
    let (mut save_first, mut go, mut stay) = (false, false, false);
    let answer = egui::Modal::new(egui::Id::unique("unsaved-work")).show(ctx, |ui| {
        ui.set_width(360.0);
        ui.heading("Save your work first?");
        ui.add_space(4.0);
        ui.label("This world has changes that aren't in a file yet.");
        if not_in_world {
            ui.label("Coasts changed since the last \"Generate world\" aren't part of the world, and can't be saved. To keep them, stay and generate first.");
        }
        ui.add_space(10.0);
        ui.horizontal(|ui| {
            save_first = ui.add_enabled(app.world.is_some(), egui::Button::new("Save")).clicked();
            go = ui.button("Don't save").clicked();
            stay = ui.button("Stay").clicked();
        });
    });
    if stay || answer.should_close() {
        app.document.asking = None;
        return;
    }
    if save_first {
        let saved = save(app);
        go = saved.is_ok();
        app.tell(saved);
        app.document.asking = None;
    }
    if go {
        app.document.asking = None;
        match next {
            Next::Quit => {
                app.document.leave = true;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
            Next::Open(which) => {
                let opened = open_now(app, which, rs);
                app.tell(opened);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_new_world_never_takes_another_ones_file() {
        let dir = std::env::temp_dir().join(format!("rg-documents-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        assert_eq!(free_path(&dir, 12), dir.join("world-12.rgworld"));
        fs::write(dir.join("world-12.rgworld"), "").unwrap();
        fs::write(dir.join("world-12-2.rgworld"), "").unwrap();
        assert_eq!(free_path(&dir, 12), dir.join("world-12-3.rgworld"));
        fs::remove_dir_all(&dir).unwrap();

        let mut d = Document { path: Some("klerga.rgworld".into()), ..Default::default() };
        d.new_world(Some(12), 12);
        assert!(d.path.is_some());
        d.new_world(Some(12), 13);
        assert!(d.path.is_none());
    }
}
