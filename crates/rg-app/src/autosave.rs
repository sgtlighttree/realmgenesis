//! Every few minutes, a copy of work that no file has goes to `~/RealmGenesis/autosaves/`, on a
//! thread of its own. The last few are kept.

use crate::app::{RealmApp, now_s};
use crate::documents::{EXTENSION, Work, folder};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, TryRecvError, channel};

const EVERY_S: f64 = 180.0;
const KEEP: usize = 5;
const FOLDER: &str = "autosaves";

#[derive(Default)]
pub struct Autosave {
    /// When the app looked last.
    looked_s: f64,
    /// What the last copy holds.
    copied: Option<Work>,
    /// What is being written, and how it went.
    writing: Option<(Work, Receiver<Result<(), String>>)>,
}

/// Is it one of our copies? It must not become the world's file: the next copies overwrite it.
pub fn is_copy(path: &Path) -> bool {
    path.parent().and_then(|p| p.file_name()).is_some_and(|f| f == FOLDER)
}

/// The copies, newest first.
pub fn copies() -> Vec<PathBuf> {
    folder().map_or(Vec::new(), |dir| newest_first(&dir.join(FOLDER)))
}

fn newest_first(dir: &Path) -> Vec<PathBuf> {
    let files = std::fs::read_dir(dir).into_iter().flatten().flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == EXTENSION));
    let mut all: Vec<_> = files.map(|p| (std::fs::metadata(&p).and_then(|m| m.modified()).ok(), p)).collect();
    all.sort();
    all.into_iter().rev().map(|(_, p)| p).collect()
}

/// Call once a frame.
pub fn poll(app: &mut RealmApp, ctx: &egui::Context) {
    let every_s = std::env::var("RG_AUTOSAVE").ok().and_then(|v| v.parse().ok()).unwrap_or(EVERY_S);
    if let Some((work, rx)) = app.autosave.writing.take() {
        match rx.try_recv() {
            Err(TryRecvError::Empty) => {
                app.autosave.writing = Some((work, rx));
                return ctx.request_repaint_after(std::time::Duration::from_millis(500));
            }
            Ok(Ok(())) => {
                app.autosave.copied = Some(work);
                app.log("A copy of your work is in autosaves.");
            }
            // It is tried again next time.
            Ok(Err(why)) => app.log(format!("⚠ Autosave: {why}")),
            Err(TryRecvError::Disconnected) => app.log("⚠ Autosave didn't come to an end. That is a bug."),
        }
    }
    let now = now_s();
    if now - app.autosave.looked_s < every_s {
        return;
    }
    // Between two states the copy could hold neither.
    if app.generating() || app.people_job.is_some() || ctx.input(|i| i.pointer.any_down()) {
        return;
    }
    app.autosave.looked_s = now;
    let Some((world, work)) = crate::documents::to_copy(app) else { return };
    if app.autosave.copied.as_ref() == Some(&work) {
        return;
    }
    let name = app.document.path.as_deref().and_then(|p| p.file_stem()).map_or(format!("world-{}", world.params.tectonics.seed), |n| n.to_string_lossy().into_owned());
    let (tx, rx) = channel();
    let write = move || {
        rg_geo::lower_priority();
        let _ = tx.send(folder().and_then(|dir| copy(&world, &dir.join(FOLDER), &name)));
    };
    if std::thread::Builder::new().name("autosave".into()).spawn(write).is_ok() {
        app.autosave.writing = Some((work, rx));
        ctx.request_repaint_after(std::time::Duration::from_millis(500));
    }
}

fn copy(world: &rg_pipeline::World, dir: &Path, name: &str) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    let time = web_time::SystemTime::now().duration_since(web_time::UNIX_EPOCH).unwrap_or_default().as_secs();
    crate::documents::write(world, &dir.join(format!("{name}~{time}.{EXTENSION}")))?;
    // Only our own copies are in this folder.
    for old in newest_first(dir).into_iter().skip(KEEP) {
        let _ = std::fs::remove_file(old);
    }
    // The app was closed while it wrote these.
    let left = std::fs::read_dir(dir).into_iter().flatten().flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "rgworld-unfinished"));
    left.for_each(|p| drop(std::fs::remove_file(p)));
    Ok(())
}

/// "klerga" for `klerga~1766700000.rgworld`.
pub fn title(path: &Path) -> String {
    let stem = path.file_stem().map_or(String::new(), |n| n.to_string_lossy().into_owned());
    stem.rsplit_once('~').map_or(stem.clone(), |(name, _)| name.to_string())
}
