//! Commands that write files. Exports go to `~/RealmGenesis/`; the world's own file is in
//! `documents.rs`. The web preview can't write files from inside its sandbox, so it reports that
//! instead.

use crate::app::RealmApp;
use crate::commands::Command;
#[cfg(not(target_arch = "wasm32"))]
use crate::documents::folder;

pub fn handle(app: &mut RealmApp, c: Command, rs: &egui_wgpu::RenderState) {
    let result = run(app, &c, rs);
    app.tell(result);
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
    match c {
        Command::SaveWorld => crate::documents::save(app),
        Command::SaveWorldAs => crate::documents::save_as(app),
        Command::OpenWorld(which) => crate::documents::open(app, which.clone(), rs),
        Command::ExportMaps => {
            if let Some(job) = &app.export_job {
                job.cancel();
                return Ok("Stopping the export".into());
            }
            let w = app.world.as_ref().ok_or("nothing to export yet")?;
            let seed = w.params.tectonics.seed;
            let folder = dir.join(format!("export-{seed}"));
            let msg = format!("Exporting maps to {}", folder.display());
            app.export_job = Some(crate::exporting::ExportJob::spawn(w.clone(), crate::exporting::WIDTH, app.clouds.weather(app.layers.when), folder, format!("world-{seed}"), rg_pipeline::vector::VectorOptions { north_deg: app.people.north_deg, ..Default::default() })?);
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
        Command::ExportFlat => {
            if app.export_job.is_some() {
                return Err("an export is still running".into());
            }
            let w = app.world.as_ref().ok_or("nothing to export yet")?;
            let seed = w.params.tectonics.seed;
            let what = crate::finished_maps::projection(app);
            let [lat, lon] = what.middle_deg;
            let folder = dir.join(format!("export-{seed}"));
            let name = format!("world-{seed}_{}_{lat:.0}_{lon:.0}", what.kind.key());
            let msg = format!("Writing {}", folder.join(format!("{name}.svg")).display());
            app.export_job = Some(crate::exporting::ExportJob::flat(w.clone(), what, folder, name)?);
            Ok(msg)
        }
        Command::SaveMap => {
            if app.export_job.is_some() {
                return Err("an export is still running".into());
            }
            let map = app.finished_maps.drawn.as_ref().ok_or("draw the map first")?;
            let name = map.free_name(&dir);
            let msg = format!("Saving the map in {}", dir.join(&name).display());
            let world = app.world.clone().ok_or("there is no world yet")?;
            let drawn = (!app.finished_maps.changed()).then(|| map.sheet.clone());
            let plan = app.finished_maps.wanted(&map.plan);
            app.export_job = Some(crate::exporting::ExportJob::finished_map(world, plan, drawn, map.pixels(), dir.join(&name), name)?);
            crate::my_maps::keep(app);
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
        Command::ExportGame => {
            if app.export_job.is_some() {
                return Err("an export is still running".into());
            }
            let w = app.world.clone().ok_or("nothing to export yet")?;
            let seed = w.params.tectonics.seed;
            let g = &app.game;
            let (window, name) = match g.close_up {
                Some(id) => (None, format!("world-{seed}_close-up-{}", id + 1)),
                None => {
                    let seen = crate::ui::game::seen(app).ok_or("zoom in first")?;
                    let (lat, lon) = (seen.centre.z.asin().to_degrees(), seen.centre.y.atan2(seen.centre.x).to_degrees());
                    (Some(seen), format!("world-{seed}_{lat:.1}_{lon:.1}"))
                }
            };
            let folder = dir.join(format!("export-{seed}"));
            let what = crate::exporting::GameExport { close_up: g.close_up, window, engine: g.engine, points: g.engine.sizes()[g.size], width_m: g.width_km * 1000.0, taller: g.taller };
            let msg = format!("Exporting for {} to {}", g.engine.title(), folder.display());
            app.export_job = Some(crate::exporting::ExportJob::game(w, what, folder, name)?);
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
        Command::ExportTown(id) => {
            if app.export_job.is_some() {
                return Err("an export is still running".into());
            }
            let w = app.world.clone().ok_or("nothing to export yet")?;
            let a = w.alive.as_ref().ok_or("nobody lives here")?;
            let index = a.society.settlements.iter().position(|t| t.id.0 == *id).ok_or("this town is gone")?;
            let name: String = a.name(rg_pipeline::alive::rg_names::Kind::Settlement, *id).map_or("town", |n| &n.ascii).chars().map(|c| if c.is_ascii_alphanumeric() { c } else { '-' }).collect();
            let folder = dir.join(format!("export-{}", w.params.tectonics.seed)).join("towns");
            let name = format!("{name}-{id}");
            let msg = format!("Saving the town as {}", folder.join(format!("{name}.glb")).display());
            app.export_job = Some(crate::exporting::ExportJob::town(w, index, folder, name)?);
            Ok(msg)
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

/// Show the folder of worlds in the Finder or its like.
#[cfg(not(target_arch = "wasm32"))]
pub fn show_folder(app: &mut RealmApp) {
    let program = if cfg!(target_os = "macos") { "open" } else if cfg!(windows) { "explorer" } else { "xdg-open" };
    let shown = folder().and_then(|dir| std::process::Command::new(program).arg(&dir).spawn().map(|_| String::new()).map_err(|_| format!("The files are in {}", dir.display())));
    app.tell(shown);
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
