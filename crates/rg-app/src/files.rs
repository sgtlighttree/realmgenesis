//! Save, load and export. Native builds use a fixed folder, `~/RealmGenesis/`, so no file
//! dialog dependency is needed for the MVP. The web preview can't write files from inside
//! its sandbox, so it reports that instead.

use crate::app::RealmApp;
use crate::commands::Command;

pub fn handle(app: &mut RealmApp, c: Command, rs: &egui_wgpu::RenderState) {
    let result = run(app, &c, rs);
    let msg = match result {
        Ok(msg) => msg,
        Err(e) => format!("⚠ {e}"),
    };
    app.log(msg.clone());
    app.status = msg;
}

#[cfg(target_arch = "wasm32")]
fn run(_app: &mut RealmApp, _c: &Command, _rs: &egui_wgpu::RenderState) -> Result<String, String> {
    Err("Saving and exporting work in the desktop app; the web preview can't write files.".into())
}

#[cfg(not(target_arch = "wasm32"))]
fn run(app: &mut RealmApp, c: &Command, rs: &egui_wgpu::RenderState) -> Result<String, String> {
    use rg_pipeline::alive::Scope;
    use std::fs;
    let dir = folder()?;
    fs::create_dir_all(&dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    match c {
        Command::SaveWorld => {
            let w = app.world.as_ref().ok_or("nothing to save yet")?;
            let path = dir.join(format!("world-{}.rgworld", w.params.tectonics.seed));
            // Into a file beside it first, so that a crash or a full disk can't destroy the
            // last good save.
            let unfinished = path.with_extension("rgworld-unfinished");
            let mut file = std::io::BufWriter::new(fs::File::create(&unfinished).map_err(|e| e.to_string())?);
            // Edits that the people haven't followed yet go into the file too. Loading works
            // them out.
            let waiting = w.alive.is_some() && w.params.tectonics.seed == app.params.tectonics.seed && !w.params.alive.edits.same_places(&app.params.alive.edits);
            let world_file = if waiting {
                let mut with_edits = rg_pipeline::World::clone(w);
                with_edits.params.alive = app.params.alive.clone();
                if let Some(a) = &mut with_edits.alive {
                    a.behind = true;
                }
                rg_pipeline::file::to_file(&with_edits)
            } else {
                rg_pipeline::file::to_file(w)
            };
            world_file.write_to(&mut file).map_err(|e| e.to_string())?;
            file.into_inner().map_err(|e| e.to_string())?.sync_all().map_err(|e| e.to_string())?;
            fs::rename(&unfinished, &path).map_err(|e| e.to_string())?;
            let note = if waiting { ". Your last edits are in it; the app finishes them when it opens the file" } else { "" };
            Ok(format!("Saved {}{note}", path.display()))
        }
        Command::LoadWorld => {
            let latest = fs::read_dir(&dir)
                .map_err(|e| e.to_string())?
                .filter_map(|e| e.ok())
                .filter(|e| e.path().extension().is_some_and(|x| x == "rgworld"))
                .max_by_key(|e| e.metadata().and_then(|m| m.modified()).ok())
                .ok_or(format!("no .rgworld files in {}", dir.display()))?
                .path();
            let file = fs::File::open(&latest).map_err(|e| e.to_string())?;
            let wf = rg_world::WorldFile::read_from(std::io::BufReader::new(file)).map_err(|e| e.to_string())?;
            let world = rg_pipeline::file::from_file(&wf)?;
            app.params = world.params.clone();
            app.world = Some(std::sync::Arc::new(world));
            app.people_job = None;
            app.people_history.clear();
            app.after_world_changed(rs, true);
            // Saved before the people had followed the last edits.
            let edits = &app.params.alive.edits;
            let unfinished = |w: &rg_pipeline::World| w.alive.as_ref().is_some_and(|a| a.behind) && !edits.same_places(&Default::default());
            if app.world.as_ref().is_some_and(|w| unfinished(w)) {
                app.push(Command::UpdatePeople);
            }
            Ok(format!("Loaded {}", latest.display()))
        }
        Command::ExportMaps => {
            if let Some(job) = &app.export_job {
                job.cancel();
                return Ok("Stopping the export".into());
            }
            let w = app.world.as_ref().ok_or("nothing to export yet")?;
            let seed = w.params.tectonics.seed;
            let folder = dir.join(format!("export-{seed}"));
            let msg = format!("Exporting maps to {}", folder.display());
            app.export_job = Some(crate::exporting::ExportJob::spawn(w.clone(), crate::exporting::WIDTH, folder, format!("world-{seed}"), rg_pipeline::vector::VectorOptions { north_deg: app.people.north_deg, ..Default::default() })?);
            Ok(msg)
        }
        Command::ExportView => {
            if app.export_job.is_some() {
                return Err("an export is still running".into());
            }
            let region = app.shown_region().ok_or("zoom in first: the view shows too much for one flat map")?;
            let w = app.world.as_ref().ok_or("nothing to export yet")?;
            let seed = w.params.tectonics.seed;
            let folder = dir.join(format!("export-{seed}"));
            let [lat, lon] = region.centre_deg;
            let side = |v: f64, plus, minus| format!("{:.2}{}", v.abs(), if v < 0.0 { minus } else { plus });
            let name = format!("world-{seed}_view_{}_{}_{:.0}km", side(lat, 'N', 'S'), side(lon, 'E', 'W'), region.size_km[0]);
            let msg = format!("Writing {}", folder.join(format!("{name}.svg")).display());
            app.export_job = Some(crate::exporting::ExportJob::region(w.clone(), region, folder, name)?);
            Ok(msg)
        }
        Command::ExportCloseUp(id) => {
            if app.export_job.is_some() {
                return Err("an export is still running".into());
            }
            let w = app.world.as_ref().ok_or("nothing to export yet")?;
            let seed = w.params.tectonics.seed;
            let folder = dir.join(format!("export-{seed}"));
            let msg = format!("Saving the close-up to {}", folder.display());
            app.export_job = Some(crate::exporting::ExportJob::close_up(w.clone(), *id, folder, format!("world-{seed}_close-up-{}", id + 1))?);
            Ok(msg)
        }
        Command::ExportGazetteer(scope) => {
            let w = app.world.as_ref().ok_or("nothing to export yet")?;
            let text = rg_pipeline::alive::gazetteer(w, *scope, app.people.north_deg)?;
            let what = match scope {
                Scope::World => String::new(),
                Scope::State(id) => format!("-state-{id}"),
                Scope::Around { town, .. } => format!("-town-{town}"),
            };
            let folder = dir.join(format!("export-{}", w.params.tectonics.seed));
            fs::create_dir_all(&folder).map_err(|e| format!("can't create {}: {e}", folder.display()))?;
            let path = folder.join(format!("gazetteer{what}.json"));
            fs::write(&path, text).map_err(|e| format!("can't write {}: {e}", path.display()))?;
            Ok(format!("Wrote {}", path.display()))
        }
        Command::ExportArms(state) => {
            use rg_pipeline::alive::{rg_arms, rg_names::Kind, rg_realms::StateId};
            let w = app.world.as_ref().ok_or("nothing to export yet")?;
            let a = w.alive.as_ref().ok_or("nobody lives here")?;
            let arms = a.arms(StateId(*state)).ok_or("this state has no arms yet")?.shown;
            // The name for people, the number because two states may be called the same.
            let name: String = a.name(Kind::State, *state).map_or("", |n| &n.ascii).chars().map(|c| if c.is_ascii_alphanumeric() { c } else { '-' }).collect();
            let folder = dir.join(format!("export-{}", w.params.tectonics.seed)).join("arms");
            fs::create_dir_all(&folder).map_err(|e| format!("can't create {}: {e}", folder.display()))?;
            let path = folder.join(format!("{name}-{state}.svg"));
            fs::write(&path, rg_arms::svg(&arms)).map_err(|e| format!("can't write {}: {e}", path.display()))?;
            const WIDTH: usize = 1024;
            let (height, rgba) = rg_arms::raster(&arms, WIDTH);
            write_png_rgba(&path.with_extension("png"), WIDTH as u32, height as u32, &rgba)?;
            Ok(format!("Wrote {} and .png", path.display()))
        }
        _ => Ok(String::new()),
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn folder() -> Result<std::path::PathBuf, String> {
    let home = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .ok_or("can't find the home folder")?;
    Ok(std::path::PathBuf::from(home).join("RealmGenesis"))
}

/// Where F12 screenshots go: `~/RealmGenesis/shots/shot-<unix seconds>.png`.
#[cfg(not(target_arch = "wasm32"))]
pub fn shot_path() -> Result<std::path::PathBuf, String> {
    let dir = folder()?.join("shots");
    std::fs::create_dir_all(&dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let t = web_time::SystemTime::now().duration_since(web_time::UNIX_EPOCH).unwrap_or_default();
    Ok(dir.join(format!("shot-{}.png", t.as_secs())))
}

/// Write 8-bit RGBA rows (sRGB) as a PNG.
#[cfg(not(target_arch = "wasm32"))]
pub fn write_png_rgba(path: &std::path::Path, w: u32, h: u32, rgba: &[u8]) -> Result<(), String> {
    let file = std::fs::File::create(path).map_err(|e| format!("can't create {}: {e}", path.display()))?;
    let mut enc = png::Encoder::new(std::io::BufWriter::new(file), w, h);
    enc.set_color(png::ColorType::Rgba);
    enc.set_depth(png::BitDepth::Eight);
    enc.write_header().and_then(|mut wr| wr.write_image_data(rgba)).map_err(|e| e.to_string())
}
