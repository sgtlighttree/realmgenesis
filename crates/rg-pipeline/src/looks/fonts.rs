//! The fonts that come with the program, all under the SIL Open Font License (`fonts/OFL-*.txt`),
//! and those the author adds.
//! Measuring a text before it is drawn: SVG itself can't.

use resvg::usvg::fontdb;
use skrifa::instance::{LocationRef, Size};
use skrifa::{FontRef, MetadataProvider};
use serde::{Deserialize, Serialize};
use std::sync::{Arc, Mutex, RwLock};

/// A font of a look. A family that doesn't come with the program is asked for by name in the SVG,
/// and drawn with one of ours in PNG and PDF.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Font {
    pub family: String,
    pub italic: bool,
    /// 400 is regular, 700 bold.
    pub weight: u16,
}

impl Default for Font {
    fn default() -> Self {
        Self::new(ALEGREYA_SANS)
    }
}

impl Font {
    pub fn new(family: &str) -> Self {
        Self { family: family.into(), italic: false, weight: 400 }
    }

    pub fn italic(self) -> Self {
        Self { italic: true, ..self }
    }

    pub fn weight(self, weight: u16) -> Self {
        Self { weight, ..self }
    }
}

pub const FELL: &str = "IM FELL English";
pub const FELL_SC: &str = "IM FELL English SC";
pub const ALEGREYA_SANS: &str = "Alegreya Sans";
pub const ALMENDRA: &str = "Almendra";

struct File {
    family: &'static str,
    italic: bool,
    weight: u16,
    file: &'static str,
    data: &'static [u8],
}

macro_rules! file {
    ($family:expr, $italic:expr, $weight:expr, $file:literal) => {
        File { family: $family, italic: $italic, weight: $weight, file: $file, data: include_bytes!(concat!("fonts/", $file)) }
    };
}

static FILES: [File; 8] = [
    file!(ALEGREYA_SANS, false, 400, "AlegreyaSans-Regular.ttf"),
    file!(ALEGREYA_SANS, true, 400, "AlegreyaSans-Italic.ttf"),
    file!(ALEGREYA_SANS, false, 500, "AlegreyaSans-Medium.ttf"),
    file!(ALEGREYA_SANS, false, 700, "AlegreyaSans-Bold.ttf"),
    file!(FELL, false, 400, "IMFeENrm28P.ttf"),
    file!(FELL, true, 400, "IMFeENit28P.ttf"),
    file!(FELL_SC, false, 400, "IMFeENsc28P.ttf"),
    file!(ALMENDRA, false, 400, "Almendra-Regular.ttf"),
];

/// The licence of each family that comes with the program.
static LICENCES: [(&str, &str, &str); 4] = [
    (ALEGREYA_SANS, "OFL-Alegreya-Sans.txt", include_str!("fonts/OFL-Alegreya-Sans.txt")),
    (FELL, "OFL-IM-Fell-English.txt", include_str!("fonts/OFL-IM-Fell-English.txt")),
    (FELL_SC, "OFL-IM-Fell-English.txt", include_str!("fonts/OFL-IM-Fell-English.txt")),
    (ALMENDRA, "OFL-Almendra.txt", include_str!("fonts/OFL-Almendra.txt")),
];

/// The author's own font files. For the whole program, like the fonts of a computer: measuring a
/// name happens deep inside, and always needs all of them. Files are only ever added, so that the
/// numbers from [`index_of`] stay true; they stay in memory until the program ends.
static OWN: RwLock<Vec<&'static File>> = RwLock::new(Vec::new());

/// Ours first, then the author's.
fn files() -> Vec<&'static File> {
    FILES.iter().chain(OWN.read().unwrap_or_else(|e| e.into_inner()).iter().copied()).collect()
}

/// Take in a font file of the author's (`.ttf`, `.otf`), called `file`. Returns its family. One
/// that is there already is no mistake.
pub fn add(file: &str, data: Vec<u8>) -> Result<String, String> {
    let mut db = fontdb::Database::new();
    db.load_font_data(data.clone());
    let face = db.faces().next().filter(|f| f.index == 0 && !f.families.is_empty()).ok_or("this is not a font that can be used (.ttf or .otf)")?;
    let (family, italic, weight) = (face.families[0].0.clone(), face.style != fontdb::Style::Normal, face.weight.0);
    if family.contains(['\'', '"', '<', '>', '&']) || FontRef::new(&data).is_err() {
        return Err("this font can't be used".into());
    }
    if !files().iter().any(|f| (f.family, f.italic, f.weight) == (family.as_str(), italic, weight)) {
        let kept = File { family: family.clone().leak(), italic, weight, file: file.to_owned().leak(), data: data.leak() };
        OWN.write().unwrap_or_else(|e| e.into_inner()).push(Box::leak(Box::new(kept)));
    }
    Ok(family)
}

/// All font files, Alegreya Sans first.
pub fn all() -> impl Iterator<Item = &'static [u8]> {
    files().into_iter().map(|f| f.data)
}

/// Alegreya Sans, for words beside a map.
pub fn regular() -> &'static [u8] {
    FILES[0].data
}

/// The families an author can choose from: ours, then their own.
pub fn families() -> Vec<&'static str> {
    let mut out = vec![ALEGREYA_SANS, FELL, FELL_SC, ALMENDRA];
    for f in files() {
        if !out.contains(&f.family) {
            out.push(f.family);
        }
    }
    out
}

/// Font and licence files of the families, to put next to an SVG: whoever opens it needs them.
pub fn files_of(families: &[String]) -> Vec<(&'static str, &'static [u8])> {
    let wanted = |f: &str| families.iter().any(|w| w == f);
    let mut out: Vec<(&str, &[u8])> = files().into_iter().filter(|f| wanted(f.family)).map(|f| (f.file, f.data)).collect();
    out.extend(LICENCES.iter().filter(|l| wanted(l.0)).map(|l| (l.1, l.2.as_bytes())));
    out.sort_by_key(|f| f.0);
    out.dedup_by_key(|f| f.0);
    out
}

/// All of them, for drawing an SVG.
pub fn database() -> Arc<fontdb::Database> {
    // Made again when there are more files.
    static ALL: Mutex<Option<(usize, Arc<fontdb::Database>)>> = Mutex::new(None);
    let files = files();
    let mut all = ALL.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((_, db)) = all.as_ref().filter(|a| a.0 == files.len()) {
        return db.clone();
    }
    let mut db = fontdb::Database::new();
    files.iter().for_each(|f| db.load_font_data(f.data.to_vec()));
    // For names of families we don't have.
    db.set_serif_family(FELL);
    db.set_sans_serif_family(ALEGREYA_SANS);
    all.insert((files.len(), Arc::new(db))).1.clone()
}

/// The nearest of our files: its place in [`all`].
pub fn index_of(font: &Font) -> usize {
    let files = files();
    let known = files.iter().any(|f| f.family == font.family);
    let family = if known { &font.family } else { ALEGREYA_SANS };
    let unlike = |f: &File| ((f.italic != font.italic) as u32 * 1000 + (f.weight as i32 - font.weight as i32).unsigned_abs(), f.weight);
    (0..files.len()).filter(|&k| files[k].family == family).min_by_key(|&k| unlike(files[k])).unwrap_or(0)
}

/// Width of a text of size 1. Letters the font doesn't have are drawn with Alegreya Sans.
pub fn width(text: &str, font: &Font) -> f64 {
    let (own, plain) = (files()[index_of(font)], &FILES[0]);
    let of = |file: &File, c: char| -> Option<f64> {
        let f = FontRef::new(file.data).ok()?;
        let glyph = f.charmap().map(c)?;
        let metrics = f.glyph_metrics(Size::unscaled(), LocationRef::default());
        let em = f.metrics(Size::unscaled(), LocationRef::default()).units_per_em as f64;
        Some(metrics.advance_width(glyph)? as f64 / em)
    };
    text.chars().map(|c| of(own, c).or_else(|| of(plain, c)).unwrap_or(0.55)).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn texts_can_be_measured() {
        for family in families() {
            let w = width("Veldrāmar", &Font::new(family));
            assert!((3.5..6.5).contains(&w), "{family}: {w}");
        }
        let regular = width("Orrun", &Font::new(ALEGREYA_SANS));
        assert!(width("Orrun", &Font::new(ALEGREYA_SANS).weight(700)) > regular);
        assert_eq!(width("Orrun", &Font::new("Papyrus")), regular);
        // (Other tests may add some at the same time.)
        let ours = database().faces().count();
        assert!(ours >= FILES.len());
        assert!(add("x.ttf", b"no font".to_vec()).is_err());
        // One of ours again: nothing new.
        assert_eq!(add("again.ttf", FILES[7].data.to_vec()).as_deref(), Ok(ALMENDRA));
        assert_eq!(files().len(), database().faces().count());
        assert_eq!(files()[index_of(&Font::new(ALMENDRA))].file, "Almendra-Regular.ttf");
        let names: Vec<_> = files_of(&[FELL.into(), FELL_SC.into()]).into_iter().map(|f| f.0).collect();
        assert_eq!(names, ["IMFeENit28P.ttf", "IMFeENrm28P.ttf", "IMFeENsc28P.ttf", "OFL-IM-Fell-English.txt"]);
    }
}
