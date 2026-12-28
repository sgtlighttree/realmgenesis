//! The fonts that come with the program, all under the SIL Open Font License (`fonts/OFL-*.txt`).
//! Measuring a text before it is drawn: SVG itself can't.

use resvg::usvg::fontdb;
use skrifa::instance::{LocationRef, Size};
use skrifa::{FontRef, MetadataProvider};
use serde::{Deserialize, Serialize};
use std::sync::{Arc, LazyLock};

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

/// All font files, Alegreya Sans first.
pub fn all() -> impl Iterator<Item = &'static [u8]> {
    FILES.iter().map(|f| f.data)
}

/// Alegreya Sans, for words beside a map.
pub fn regular() -> &'static [u8] {
    FILES[0].data
}

/// The families an author can choose from.
pub fn families() -> [&'static str; 4] {
    [ALEGREYA_SANS, FELL, FELL_SC, ALMENDRA]
}

/// Font and licence files of the families, to put next to an SVG: whoever opens it needs them.
pub fn files_of(families: &[String]) -> Vec<(&'static str, &'static [u8])> {
    let wanted = |f: &str| families.iter().any(|w| w == f);
    let mut out: Vec<(&str, &[u8])> = FILES.iter().filter(|f| wanted(f.family)).map(|f| (f.file, f.data)).collect();
    out.extend(LICENCES.iter().filter(|l| wanted(l.0)).map(|l| (l.1, l.2.as_bytes())));
    out.sort_by_key(|f| f.0);
    out.dedup_by_key(|f| f.0);
    out
}

/// All of them, for drawing an SVG.
pub fn database() -> Arc<fontdb::Database> {
    static ALL: LazyLock<Arc<fontdb::Database>> = LazyLock::new(|| {
        let mut db = fontdb::Database::new();
        FILES.iter().for_each(|f| db.load_font_data(f.data.to_vec()));
        // For names of families we don't have.
        db.set_serif_family(FELL);
        db.set_sans_serif_family(ALEGREYA_SANS);
        Arc::new(db)
    });
    ALL.clone()
}

/// The nearest of our files: its place in [`all`].
pub fn index_of(font: &Font) -> usize {
    let known = FILES.iter().any(|f| f.family == font.family);
    let family = if known { &font.family } else { ALEGREYA_SANS };
    let unlike = |f: &File| ((f.italic != font.italic) as u32 * 1000 + (f.weight as i32 - font.weight as i32).unsigned_abs(), f.weight);
    (0..FILES.len()).filter(|&k| FILES[k].family == family).min_by_key(|&k| unlike(&FILES[k])).unwrap_or(0)
}

/// Width of a text of size 1. Letters the font doesn't have are drawn with Alegreya Sans.
pub fn width(text: &str, font: &Font) -> f64 {
    let index = index_of(font);
    let of = |k: usize, c: char| -> Option<f64> {
        let f = FontRef::new(FILES[k].data).ok()?;
        let glyph = f.charmap().map(c)?;
        let metrics = f.glyph_metrics(Size::unscaled(), LocationRef::default());
        let em = f.metrics(Size::unscaled(), LocationRef::default()).units_per_em as f64;
        Some(metrics.advance_width(glyph)? as f64 / em)
    };
    text.chars().map(|c| of(index, c).or_else(|| of(0, c)).unwrap_or(0.55)).sum()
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
        assert_eq!(database().faces().count(), FILES.len());
        let names: Vec<_> = files_of(&[FELL.into(), FELL_SC.into()]).into_iter().map(|f| f.0).collect();
        assert_eq!(names, ["IMFeENit28P.ttf", "IMFeENrm28P.ttf", "IMFeENsc28P.ttf", "OFL-IM-Fell-English.txt"]);
    }
}
