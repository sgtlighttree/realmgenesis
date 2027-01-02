//! Map export on a background thread: images of 8192 px and the vector maps take about 30 s, and the app must keep
//! drawing meanwhile. Native only, like `worldgen.rs` (the module compiles everywhere).

use rg_geo::{MapProjection, Window};
use rg_pipeline::World;
use rg_pipeline::close_up::only_kept;
use rg_pipeline::clouds::Weather;
use rg_pipeline::export_close_up::export_close_up;
use rg_pipeline::export_game::{self, Engine, Source, What};
use rg_pipeline::export_raster::{export_projected, export_rasters};
use rg_pipeline::looks::{self, MapPlan, Sheet};
use rg_pipeline::vector::{RegionalMap, VectorOptions, export_region, export_vectors, export_world_map};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::sync::Arc;

/// Pixels across the exported maps (half as many down).
pub const WIDTH: u32 = 8192;

/// What [`ExportJob::game`] writes: a close-up by its number, or else any square of the planet.
pub struct GameExport {
    pub close_up: Option<u32>,
    pub window: Option<Window>,
    pub engine: Engine,
    pub points: usize,
    pub width_m: f64,
    pub taller: f64,
}

pub struct ExportJob {
    rx: Receiver<Result<usize, String>>,
    percent: Arc<AtomicU32>,
    stop: Arc<AtomicBool>,
    pub folder: PathBuf,
}

impl ExportJob {
    /// Write the maps of `world` (its own copy, so the app can go on to another world) into
    /// `folder` as `<name>_height.png` and so on, with the clouds of that `weather`.
    pub fn spawn(world: Arc<World>, width: u32, weather: Weather, folder: PathBuf, name: String, vector: VectorOptions) -> Result<Self, String> {
        let (world, dir) = (only_kept(world), folder.clone());
        Self::run(folder, move |report| {
            let images = export_rasters(&world, width, weather, &dir, &name, &|share| report(share * 0.75))?;
            let vectors = export_vectors(&world, &vector, &[], &dir, &name, &|share| report(0.75 + share * 0.25))?;
            Ok(images.len() + vectors.len())
        })
    }

    /// Write the whole world, flattened as `what` says: a vector map and pictures.
    pub fn flat(world: Arc<World>, what: MapProjection, folder: PathBuf, name: String) -> Result<Self, String> {
        let (world, dir) = (only_kept(world), folder.clone());
        Self::run(folder, move |report| {
            export_world_map(&world, what, Some(15.0), &dir, &name, &|share| report(share * 0.5))?;
            Ok(1 + export_projected(&world, what, WIDTH, &dir, &name, &|share| report(0.5 + share * 0.5))?.len())
        })
    }

    /// Write a map of a part of `world` into `folder`.
    pub fn region(world: Arc<World>, region: RegionalMap, folder: PathBuf, name: String) -> Result<Self, String> {
        let (world, dir) = (only_kept(world), folder.clone());
        Self::run(folder, move |report| export_region(&world, region, &dir, &name, report).map(|_| 1))
    }

    /// Write one close-up of `world` into `folder`.
    pub fn close_up(world: Arc<World>, id: u32, folder: PathBuf, name: String) -> Result<Self, String> {
        let (world, dir) = (only_kept(world), folder.clone());
        Self::run(folder, move |_| {
            let close_up = world.close_ups.iter().find(|c| c.id == id).ok_or("this close-up is gone")?;
            Ok(export_close_up(&world, close_up, &dir, &name)?.len())
        })
    }

    /// Write a landscape for a game engine into a folder of its own in `folder`.
    pub fn game(world: Arc<World>, g: GameExport, folder: PathBuf, name: String) -> Result<Self, String> {
        let (world, dir) = (only_kept(world), folder.clone());
        Self::run(folder.join(format!("{name}_{}", g.engine.word())), move |report| {
            let from = match (g.close_up, g.window) {
                (Some(id), _) => Source::CloseUp(world.close_ups.iter().find(|c| c.id == id).ok_or("this close-up is gone")?),
                (None, Some(w)) => Source::Region(w),
                (None, None) => return Err("no place chosen".into()),
            };
            let what = What { from, points: g.points, width_m: g.width_m, taller: g.taller };
            let made = export_game::export(&world, &what, g.engine, &dir, &name, report)?;
            Ok(std::fs::read_dir(made).map_err(|e| e.to_string())?.count())
        })
    }

    /// Write settlement `index` in 3D. With the ground as it is shown, so also with close-ups that are only
    /// there to look at.
    pub fn town(world: Arc<World>, index: usize, folder: PathBuf, name: String) -> Result<Self, String> {
        let dir = folder.clone();
        Self::run(folder, move |report| rg_pipeline::export_town::export_town(&world, index, &dir, &name, report).map(|_| 1))
    }

    /// Write a finished map. `drawn`: it is ready, as in `plan`. With a picture `pixels` along its longer side.
    pub fn finished_map(world: Arc<World>, plan: MapPlan, drawn: Option<Arc<Sheet>>, pixels: u32, folder: PathBuf, name: String) -> Result<Self, String> {
        let (world, dir) = (only_kept(world), folder.clone());
        Self::run(folder, move |_| {
            let sheet = drawn.map_or_else(|| looks::sheet(&world, &plan).map(Arc::new), Ok)?;
            Ok(looks::write(&sheet.svg, &plan, Some(pixels), &dir, &name)?.len())
        })
    }

    /// Run `work` on a thread. It reports the finished share, stops when told `false`, and gives back
    /// how many files it wrote.
    fn run(folder: PathBuf, work: impl FnOnce(&dyn Fn(f64) -> bool) -> Result<usize, String> + Send + 'static) -> Result<Self, String> {
        let (tx, rx) = channel();
        let (percent, stop) = (Arc::new(AtomicU32::new(0)), Arc::new(AtomicBool::new(false)));
        let (shown, stop_flag) = (Arc::clone(&percent), Arc::clone(&stop));
        std::thread::Builder::new()
            .name("map-export".into())
            .spawn(move || {
                rg_geo::lower_priority();
                let report = |share: f64| {
                    shown.store((share * 100.0) as u32, Ordering::Relaxed);
                    !stop_flag.load(Ordering::Relaxed)
                };
                let _ = tx.send(work(&report));
            })
            .map_err(|e| e.to_string())?;
        Ok(Self { rx, percent, stop, folder })
    }

    pub fn percent(&self) -> u32 {
        self.percent.load(Ordering::Relaxed)
    }

    /// Ask the thread to stop at its next band of rows. An earlier export stays untouched.
    pub fn cancel(&self) {
        self.stop.store(true, Ordering::Relaxed);
    }

    /// The number of files written, or what went wrong; `None` while it is still working.
    pub fn poll(&self) -> Option<Result<usize, String>> {
        match self.rx.try_recv() {
            Ok(result) => Some(result),
            Err(TryRecvError::Empty) => None,
            Err(TryRecvError::Disconnected) => Some(Err("the export thread stopped".into())),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The button's whole path: the maps arrive, from the world as it was when pressed.
    #[test]
    fn exports_in_the_background() {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.res = 32;
        p.erosion.enabled = false;
        let dir = std::env::temp_dir().join(format!("rg-export-test-{}", std::process::id()));
        let job = ExportJob::spawn(Arc::new(rg_pipeline::generate(&p)), 256, Weather::default(), dir.clone(), "world-1".into(), VectorOptions::default()).unwrap();
        let files = loop {
            if let Some(r) = job.poll() {
                break r.unwrap();
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
        };
        let found = std::fs::read_dir(&dir).unwrap().count();
        assert!(dir.join("world-1_height.exr").exists() && dir.join("world-1.json").exists() && dir.join("world-1_map.svg").exists());
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(found, files);
    }
}
