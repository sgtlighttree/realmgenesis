//! The world as a file: which file it is, saving, opening, and the question before work by hand
//! would be lost. Native only: the web preview can't write files.

use crate::app::RealmApp;
use crate::before::of_shown;
use crate::commands::{Command, Open};
use crate::history::same_edits;
use rg_pipeline::{close_up, World};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use crate::ui::welcome::Kind;

pub const EXTENSION: &str = "rgworld";

/// What someone makes by hand or sets, as opposed to what the seed gives.
#[derive(Clone)]
pub struct Work {
    coasts: rg_pipeline::mask::Conditioning,
    mountains: rg_pipeline::by_hand::ByHand,
    climate: rg_pipeline::climate_by_hand::ClimateEdits,
    planet: rg_pipeline::PlanetParams,
    people: rg_pipeline::alive::AliveParams,
    /// What the shown world was made with, without its seed, size and coasts. (Sliders that no
    /// world was made with yet aren't work.)
    land: (rg_pipeline::TectonicsParams, rg_pipeline::ErosionParams),
    close_ups: Vec<(rg_geo::Window, rg_pipeline::LandShape)>,
    shape: rg_pipeline::LandShape,
    maps: Vec<rg_pipeline::looks::KeptMap>,
}

impl PartialEq for Work {
    fn eq(&self, o: &Work) -> bool {
        same_edits(&self.coasts, &o.coasts) && self.mountains == o.mountains && self.climate == o.climate && self.planet == o.planet && self.people == o.people && self.land == o.land && self.close_ups == o.close_ups && self.shape == o.shape && self.maps == o.maps
    }
}

impl Work {
    fn of(params: &rg_pipeline::WorldParams, world: Option<&World>) -> Self {
        let made = world.map_or(rg_pipeline::WorldParams::default(), |w| w.params.clone());
        let (mut ground, mut erosion) = (made.tectonics, made.erosion);
        (ground.seed, ground.res, ground.conditioning, ground.by_hand, erosion.seed) = (0, 0, Default::default(), Default::default(), 0);
        Work {
            coasts: params.tectonics.conditioning.clone(),
            mountains: params.tectonics.by_hand.clone(),
            climate: params.climate_by_hand.clone(),
            planet: planet(params),
            people: params.alive.clone(),
            land: (ground, erosion),
            close_ups: world.map_or(Vec::new(), |w| close_up::kept(w).map(|c| (c.window, c.shape)).collect()),
            shape: params.shape,
            maps: params.maps.clone(),
        }
    }
}

/// Its radius follows `tectonics.radius_m` only when a world is made.
fn planet(params: &rg_pipeline::WorldParams) -> rg_pipeline::PlanetParams {
    rg_pipeline::PlanetParams { radius_m: params.tectonics.radius_m, ..params.planet }
}

/// What to do once the question is answered.
#[derive(Clone)]
enum Next {
    Quit,
    Open(Open),
    /// Make another world, which would drop this one's close-ups.
    Make(Command),
    /// Begin with another kind of world.
    New(Kind),
}

pub struct Document {
    /// Where the shown world was opened from or saved to. `None`: not yet in a file.
    pub path: Option<PathBuf>,
    /// The work that is in that file (or in none, right after the start).
    saved: Work,
    asking: Option<Next>,
    /// The question has been answered: the window may close.
    leave: bool,
}

impl Default for Document {
    fn default() -> Self {
        Document { path: None, saved: Work::of(&Default::default(), None), asking: None, leave: false }
    }
}

impl Document {
    /// The question is open: keys are for it alone.
    pub fn asks(&self) -> bool {
        self.asking.is_some()
    }

    /// A new world was made. With another seed or other imported maps it is another world, and
    /// doesn't go into the old one's file. Nor does the same one if that would cost close-ups,
    /// which take minutes to make.
    pub fn new_world(&mut self, before: Option<&rg_pipeline::WorldParams>, now: &rg_pipeline::WorldParams) {
        let maps = |p: &rg_pipeline::WorldParams| p.tectonics.conditioning.masks.iter().map(|m| Arc::clone(&m.data)).collect::<Vec<_>>();
        let same = before.is_some_and(|b| {
            let (old, new) = (maps(b), maps(now));
            let kept = old.iter().any(|o| new.iter().any(|n| Arc::ptr_eq(o, n)));
            b.tectonics.seed == now.tectonics.seed && (kept || (old.is_empty() && new.is_empty()))
        });
        if !same || !self.saved.close_ups.is_empty() {
            self.path = None;
        }
        self.saved.close_ups.clear();
    }
}

/// Is there work that no file has?
fn unsaved(app: &RealmApp) -> bool {
    Work { close_ups: close_ups(app), ..Work::of(of_shown(app), app.world.as_deref()) } != app.document.saved
}

/// The places and shapes of those that belong to the shown world or are on their way into it.
fn close_ups(app: &RealmApp) -> Vec<(rg_geo::Window, rg_pipeline::LandShape)> {
    let Some(w) = &app.world else { return Vec::new() };
    let mut all = w.close_ups.clone();
    app.close_ups.apply_waiting(&mut all);
    all.iter().filter(|c| c.kept).map(|c| (c.window, c.shape)).collect()
}

/// Are there close-ups that no file has?
fn unsaved_close_ups(app: &RealmApp) -> bool {
    close_ups(app).iter().any(|c| !app.document.saved.close_ups.contains(c))
}

/// Ask before another world takes the place of one with close-ups that no file has, or with one in
/// the making.
pub fn ask_before(app: &mut RealmApp, c: &Command) -> bool {
    let lost = app.close_ups.making().is_some() || unsaved_close_ups(app);
    if lost {
        app.document.asking = Some(Next::Make(c.clone()));
    }
    lost
}

/// The same before another kind of world, which takes over no coasts and settings either.
pub fn ask_before_new(app: &mut RealmApp, kind: Kind) -> bool {
    let lost = app.close_ups.making().is_some() || unsaved(app);
    if lost {
        app.document.asking = Some(Next::New(kind));
    }
    lost
}

/// Worlds opened or saved lately, the last one first, then the others in the folder.
pub fn recent() -> Vec<PathBuf> {
    let Ok(dir) = folder() else { return Vec::new() };
    let mut all: Vec<PathBuf> = fs::read_to_string(dir.join(RECENT)).unwrap_or_default().lines().map(PathBuf::from).collect();
    let time = |e: &fs::DirEntry| e.metadata().and_then(|m| m.modified()).ok();
    let mut others: Vec<_> = fs::read_dir(&dir).into_iter().flatten().flatten().map(|e| (time(&e), e.path())).collect();
    others.sort();
    all.extend(others.into_iter().rev().map(|o| o.1));
    let mut seen = std::collections::HashSet::new();
    all.retain(|p| p.extension().is_some_and(|x| x == EXTENSION) && p.exists() && seen.insert(p.clone()));
    all.truncate(12);
    all
}

const RECENT: &str = "recent.txt";

/// Put it at the top of the list of recent worlds. A list that can't be written isn't worth a word.
fn remember(app: &mut RealmApp, path: &Path) {
    let path = path.canonicalize().unwrap_or(path.to_path_buf());
    app.shell.recent.retain(|p| *p != path);
    app.shell.recent.insert(0, path);
    app.shell.recent.truncate(12);
    if let Ok(dir) = folder() {
        let list: Vec<_> = app.shell.recent.iter().map(|p| p.to_string_lossy()).collect();
        let _ = fs::write(dir.join(RECENT), list.join("\n"));
    }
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
    save_to(app, named(path)?)
}

/// The name with our extension. The dialogs of some Linux desktops don't add it; they haven't asked
/// about overwriting that file either.
fn named(path: PathBuf) -> Result<PathBuf, String> {
    if path.extension().is_some_and(|e| e.eq_ignore_ascii_case(EXTENSION)) {
        return Ok(path);
    }
    let mut name = path.into_os_string();
    name.push(format!(".{EXTENSION}"));
    let path = PathBuf::from(name);
    if path.exists() { Err(format!("{} is there already. Choose it in the list to replace it", path.display())) } else { Ok(path) }
}

fn dialog() -> rfd::FileDialog {
    rfd::FileDialog::new().add_filter("RealmGenesis world", &[EXTENSION])
}

fn save_to(app: &mut RealmApp, path: PathBuf) -> Result<String, String> {
    let world = app.world.as_ref().ok_or("nothing to save yet")?;
    let (world, waiting) = with_edits(app, world);
    write(&world, &path)?;
    app.document.saved = Work::of(&world.params, Some(&world));
    let note = if crate::climate_job::waits(app) {
        ". The new climate isn't in it yet: save again in a few seconds"
    } else if waiting { ". Your last edits are in it; the app finishes them when it opens the file" } else { "" };
    let done = format!("Saved {}{note}", path.display());
    remember(app, &path);
    app.document.path = Some(path);
    Ok(done)
}

/// The world as a file should have it, and whether edits wait in it.
fn with_edits(app: &RealmApp, world: &Arc<World>) -> (Arc<World>, bool) {
    // Edits that the people haven't followed yet go into the file too. Loading works them out.
    let params = of_shown(app);
    let waiting = world.alive.is_some() && !world.params.alive.edits.same_places(&params.alive.edits);
    if !waiting && world.params.maps == params.maps && world.params.shape == params.shape && !app.close_ups.has_waiting() {
        return (Arc::clone(world), false);
    }
    let mut w = World::clone(world);
    w.params.maps = params.maps.clone();
    w.params.shape = params.shape;
    app.close_ups.apply_waiting(&mut w.close_ups);
    if waiting {
        w.params.alive = params.alive.clone();
        if let Some(a) = &mut w.alive {
            a.behind = true;
        }
    }
    (Arc::new(w), waiting)
}

/// The world if it holds work that no file has, and what that is.
pub fn to_copy(app: &RealmApp) -> Option<(Arc<World>, Work)> {
    let world = app.world.as_ref().filter(|_| unsaved(app))?;
    let (world, _) = with_edits(app, world);
    let work = Work::of(&world.params, Some(&world));
    (work != app.document.saved).then_some((world, work))
}

/// Into a file beside it first, so that a crash or a full disk can't destroy the last good save.
pub fn write(world: &World, path: &Path) -> Result<(), String> {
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
    if app.close_ups.making().is_some() || unsaved(app) {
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
    // A copy the app made isn't a file of its own: it still has to be saved somewhere.
    let copy = crate::autosave::is_copy(&path);
    app.document = if copy { Document::default() } else { Document { saved: Work::of(&world.params, Some(&world)), path: Some(path.clone()), ..Default::default() } };
    app.world = Some(Arc::new(world));
    app.people_job = None;
    app.shell.welcome = false;
    app.shell.measure = None;
    if !copy {
        remember(app, &path);
    }
    app.people_history.clear();
    app.coasts.opened(&app.params.tectonics);
    (app.mountains, app.climate) = Default::default();
    app.finished_maps.removed = None;
    crate::my_maps::begin_another(app);
    app.after_world_changed(rs, true);
    // Saved before the people had followed the last edits, or a new climate.
    if app.world.as_ref().is_some_and(|w| w.alive.as_ref().is_some_and(|a| a.behind)) {
        app.push(crate::commands::Command::UpdatePeople);
    }
    Ok(format!("Opened {}", path.display()))
}

/// The question before work is lost, on top of everything. Call once a frame.
pub fn ask(app: &mut RealmApp, ctx: &egui::Context, rs: &egui_wgpu::RenderState) {
    let at_risk = !app.document.leave && (app.close_ups.making().is_some() || unsaved(app));
    #[cfg(target_os = "macos")]
    crate::mac::WORK_AT_RISK.store(at_risk, std::sync::atomic::Ordering::Relaxed);
    if ctx.input(|i| i.viewport().close_requested()) && at_risk {
        ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
        app.document.asking = Some(Next::Quit);
    }
    let Some(next) = app.document.asking.clone() else { return };
    let not_in_world = app.world.as_ref().is_none_or(|w| !crate::history::same_drawing(&w.params.tectonics, &of_shown(app).tectonics));
    let not_followed = app.world.as_ref().is_some_and(|w| {
        let (made, set) = (&w.params, of_shown(app));
        made.alive.settle != set.alive.settle || made.alive.realms != set.alive.realms
    });
    let climate_waits = crate::climate_job::waits(app);
    let making = app.close_ups.making().is_some();
    let can_save = match next {
        Next::Make(_) => unsaved_close_ups(app),
        _ => unsaved(app),
    };
    let (mut save_first, mut go, mut stay) = (false, false, false);
    let answer = egui::Modal::new(egui::Id::unique("unsaved-work")).show(ctx, |ui| {
        ui.set_width(360.0);
        ui.heading(if can_save { "Save your work first?" } else { "Stop the close-up?" });
        ui.add_space(4.0);
        if can_save {
            ui.label(match next {
                Next::Make(_) => "This world has close-ups that aren't in a file yet, and a new one doesn't keep them.",
                _ => "This world has changes that aren't in a file yet.",
            });
        }
        if making {
            ui.label("A close-up is still being made. It can only be saved once it's done: to keep it, stay until then.");
        }
        if can_save && not_in_world {
            ui.label("Coasts and mountains drawn since the world was made aren't part of it yet, and can't be saved. To keep them, stay and choose \"Apply changes\" first.");
        }
        if can_save && climate_waits {
            ui.label("The new climate is being worked out. Save is ready in a few seconds.");
            ctx.request_repaint_after(std::time::Duration::from_millis(100));
        } else if can_save && not_followed {
            ui.label("Its people don't follow the sliders yet. It is saved as it is shown.");
        }
        ui.add_space(10.0);
        ui.horizontal(|ui| {
            if can_save {
                save_first = ui.add_enabled(app.world.is_some() && !climate_waits, egui::Button::new("Save")).clicked();
                go = ui.button("Don't save").clicked();
            } else {
                go = ui.button("Stop it").clicked();
            }
            stay = ui.button("Stay").clicked();
        });
    });
    if stay || answer.should_close() {
        app.document.asking = None;
        if !app.generating() {
            crate::before::put_back(app);
        }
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
            Next::Open(_) | Next::Make(_) | Next::New(_) if app.generating() => app.log("Busy generating a world; that will have to wait until it's done."),
            Next::Make(c) => app.start_generation(c),
            Next::New(kind) => crate::ui::welcome::begin(app, kind),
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

        let at = |seed: u64, maps: &[&Arc<Vec<f32>>]| {
            let mut p = rg_pipeline::WorldParams::default();
            p.tectonics.seed = seed;
            p.tectonics.conditioning.masks = maps.iter().map(|m| Arc::new(import(Arc::clone(m)))).collect();
            p
        };
        let (a, b) = (Arc::new(vec![1.0]), Arc::new(vec![1.0]));
        let keeps = |before: &rg_pipeline::WorldParams, now: &rg_pipeline::WorldParams, close_ups: Vec<(rg_geo::Window, rg_pipeline::LandShape)>| {
            let mut d = Document { path: Some("klerga.rgworld".into()), ..Default::default() };
            d.saved.close_ups = close_ups;
            d.new_world(Some(before), now);
            assert!(d.saved.close_ups.is_empty());
            d.path.is_some()
        };
        assert!(keeps(&at(12, &[]), &at(12, &[]), vec![]));
        assert!(!keeps(&at(12, &[]), &at(13, &[]), vec![]));
        // One more map on the same world, and another map instead.
        assert!(keeps(&at(12, &[&a]), &at(12, &[&a, &b]), vec![]));
        assert!(!keeps(&at(12, &[&a]), &at(12, &[&b]), vec![]));
        assert!(!keeps(&at(12, &[&a]), &at(12, &[]), vec![]));
        assert!(!keeps(&at(12, &[]), &at(12, &[&a]), vec![]));
        // The file has a close-up, which the new world hasn't.
        assert!(!keeps(&at(12, &[]), &at(12, &[]), vec![(crate::close_ups::window(0.0, 0.0, 300.0, 6.371e6), Default::default())]));
    }

    fn import(data: Arc<Vec<f32>>) -> rg_pipeline::mask::RasterMask {
        use rg_pipeline::mask::*;
        RasterMask {
            data,
            w: 1,
            h: 1,
            place: Placement::WorldEquirect,
            adjust: MaskAdjust::default(),
            decode: DecodeOpts::default(),
            channel_used: Channel::Brightness,
            enabled: true,
            name: String::new(),
            source: Arc::new(vec![]),
            source_kind: String::new(),
            step: 1,
            elevation: None,
            heights: None,
            lakes: None,
        }
    }

    #[test]
    fn names_get_the_extension_but_never_another_file() {
        let dir = std::env::temp_dir().join(format!("rg-names-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("klerga.rgworld"), "").unwrap();
        assert_eq!(named(dir.join("klerga.rgworld")), Ok(dir.join("klerga.rgworld")));
        assert_eq!(named(dir.join("Dr. Klerga")), Ok(dir.join("Dr. Klerga.rgworld")));
        assert!(named(dir.join("klerga")).is_err());
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn only_work_counts_as_work() {
        // A planet of another size, whose radius the generator copies into the climate's settings.
        let mut p = rg_pipeline::WorldParams::default();
        let start = Work::of(&p, None);
        (p.tectonics.seed, p.tectonics.res) = (99, 1024);
        assert!(Work::of(&p, None) == start);
        p.tectonics.radius_m = 3.0e6;
        let asked = Work::of(&p, None);
        p.planet.radius_m = 3.0e6;
        assert!(Work::of(&p, None) == asked);
        p.planet.global_temp_offset_c = 3.0;
        assert!(Work::of(&p, None) != asked);
    }
}
