//! Map export on a background thread: images of 8192 px and the vector maps take about 30 s, and the app must keep
//! drawing meanwhile. Native only, like `worldgen.rs` (the module compiles everywhere).

use rg_pipeline::World;
use rg_pipeline::export_raster::export_rasters;
use rg_pipeline::vector::{VectorOptions, export_vectors};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::sync::Arc;

/// Pixels across the exported maps (half as many down).
pub const WIDTH: u32 = 8192;

pub struct ExportJob {
    rx: Receiver<Result<usize, String>>,
    percent: Arc<AtomicU32>,
    stop: Arc<AtomicBool>,
    pub folder: PathBuf,
}

impl ExportJob {
    /// Write the maps of `world` (its own copy, so the app can go on to another world) into
    /// `folder` as `<name>_height.png` and so on.
    pub fn spawn(world: Arc<World>, width: u32, folder: PathBuf, name: String, vector: VectorOptions) -> Result<Self, String> {
        let (tx, rx) = channel();
        let (percent, stop) = (Arc::new(AtomicU32::new(0)), Arc::new(AtomicBool::new(false)));
        let (shown, stop_flag, dir) = (Arc::clone(&percent), Arc::clone(&stop), folder.clone());
        std::thread::Builder::new()
            .name("map-export".into())
            .spawn(move || {
                crate::qos::lower_priority();
                let report = |share: f64| {
                    shown.store((share * 100.0) as u32, Ordering::Relaxed);
                    !stop_flag.load(Ordering::Relaxed)
                };
                let images = export_rasters(&world, width, &dir, &name, &|share| report(share * 0.75));
                let vectors = || export_vectors(&world, &vector, &[], &dir, &name, &|share| report(0.75 + share * 0.25));
                let files = images.and_then(|i| Ok(i.len() + vectors()?.len()));
                let _ = tx.send(files);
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
        let job = ExportJob::spawn(Arc::new(rg_pipeline::generate(&p)), 256, dir.clone(), "world-1".into(), VectorOptions::default()).unwrap();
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
