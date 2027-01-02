//! The author's own fonts for map looks (`docs/design/map-looks.md`): files in
//! `~/RealmGenesis/fonts/`. A look only knows the name of a family; without its file the letters
//! are those of Alegreya Sans.

use rg_pipeline::looks::fonts;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

/// How many of the files in `fonts::all` egui was told of, and how many of them it can draw with:
/// a new one only from the next frame on. (Static, like the list of fonts itself.)
static TOLD: AtomicUsize = AtomicUsize::new(0);
static READY: AtomicUsize = AtomicUsize::new(0);

/// Can egui draw with the font file number `k`? With an unknown font it would stop the program.
pub fn is_ready(k: usize) -> bool {
    k < READY.load(Ordering::Relaxed)
}

/// Call when egui gets the fonts there are now.
pub fn told(count: usize) {
    TOLD.store(count, Ordering::Relaxed);
}

/// Call at the start of each frame, when egui has taken what it was given.
pub fn frame_starts() {
    READY.store(TOLD.load(Ordering::Relaxed), Ordering::Relaxed);
}

#[cfg(not(target_arch = "wasm32"))]
fn folder() -> Result<PathBuf, String> {
    let dir = crate::documents::folder()?.join("fonts");
    std::fs::create_dir_all(&dir).map_err(|e| format!("can't create {}: {e}", dir.display()))?;
    Ok(dir)
}

#[cfg(target_arch = "wasm32")]
fn folder() -> Result<PathBuf, String> {
    Err("there are no files in a browser".into())
}

fn is_font(p: &Path) -> bool {
    p.extension().is_some_and(|x| x.eq_ignore_ascii_case("ttf") || x.eq_ignore_ascii_case("otf"))
}

fn read(file: &Path) -> Result<String, String> {
    let name = file.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    std::fs::read(file).map_err(|e| e.to_string()).and_then(|bytes| fonts::add(&name, bytes)).map_err(|e| format!("{name}: {e}"))
}

/// Read the files, before the first frame. What went wrong is for the console.
pub fn load() -> Vec<String> {
    let Ok(dir) = folder() else { return Vec::new() };
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir).into_iter().flatten().flatten().map(|e| e.path()).filter(|p| is_font(p)).collect();
    files.sort();
    files.iter().filter_map(|f| read(f).err()).collect()
}

/// Take these files in and keep a copy of them. Returns the family of the first.
pub fn add(files: &[PathBuf], ctx: &egui::Context) -> Result<String, String> {
    let dir = folder()?;
    let mut first = None;
    for file in files {
        let family = read(file)?;
        if let Some(name) = file.file_name().filter(|n| !dir.join(n).exists()) {
            std::fs::copy(file, dir.join(name)).map_err(|e| format!("can't copy {}: {e}", file.display()))?;
        }
        first.get_or_insert(family);
    }
    crate::ui::theme::take_fonts(ctx);
    first.ok_or_else(|| "no file was chosen".into())
}
