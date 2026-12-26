//! Finished maps: a part of the world in a chosen look, with symbols, names, title, frame, scale and
//! legend, as SVG, PDF or PNG (`docs/design/map-looks.md`).

mod draw;
pub mod fonts;
pub mod look;
mod marks;
mod names;
mod out;
pub mod page;
pub mod pdf;
mod pen;
mod place;
mod sheet;
mod survey;
mod symbols;
mod trace;

pub use look::Look;
pub use page::{Extent, Paper};

use crate::World;
use resvg::{tiny_skia, usvg};
use rg_geo::MapProjection;
use serde::{Deserialize, Serialize};
use std::io::Write;
use std::path::{Path, PathBuf};

/// A map to make. Plain data: it can be stored and used again.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MapPlan {
    pub title: String,
    /// A smaller line below; empty: none.
    #[serde(default)]
    pub subtitle: String,
    pub extent: Extent,
    /// How a map of the whole world is flattened. Not used for a region.
    #[serde(default)]
    pub projection: MapProjection,
    pub paper: Paper,
    pub upright: bool,
    pub look: Look,
    pub compass: bool,
    pub scale: bool,
    pub legend: bool,
    /// Hexes or squares for a game. Only on a map of a region: elsewhere they can't all have one size.
    #[serde(default)]
    pub grid: Option<crate::grid::Grid>,
}

impl MapPlan {
    pub fn new(title: &str, extent: Extent, look: Look) -> Self {
        Self { title: title.into(), subtitle: String::new(), extent, projection: MapProjection::default(), paper: Paper::A3, upright: false, look, compass: true, scale: true, legend: true, grid: None }
    }
}

/// The map as an SVG document.
pub fn svg(world: &World, plan: &MapPlan) -> Result<String, String> {
    draw::draw(world, plan)
}

/// The largest picture, pixels along the longer side.
pub const MAX_PIXELS: u32 = 16384;

/// Draw an SVG from [`svg`] as a PNG, `long_side` pixels along its longer side. It is drawn in
/// strips, so that a very large one doesn't need the memory for all of it at once.
pub fn png(svg: &str, long_side: u32, out: impl Write) -> Result<(), String> {
    if !(16..=MAX_PIXELS).contains(&long_side) {
        return Err(format!("a picture can be 16 to {MAX_PIXELS} pixels long, not {long_side}"));
    }
    let options = usvg::Options { fontdb: fonts::database(), font_family: fonts::ALEGREYA_SANS.into(), ..Default::default() };
    let tree = usvg::Tree::from_str(svg, &options).map_err(|e| format!("can't draw the map: {e}"))?;
    let size = tree.size();
    let scale = long_side as f32 / size.width().max(size.height());
    let [w, h] = [size.width(), size.height()].map(|v| ((v * scale).round() as u32).max(1));
    let mut png = png::Encoder::new(out, w, h);
    png.set_color(png::ColorType::Rgb);
    let mut png = png.write_header().map_err(|e| e.to_string())?;
    let mut rows = png.stream_writer().map_err(|e| e.to_string())?;
    const STRIP: u32 = 2048;
    for y in (0..h).step_by(STRIP as usize) {
        let mut strip = tiny_skia::Pixmap::new(w, STRIP.min(h - y)).ok_or("a picture needs a size")?;
        strip.fill(tiny_skia::Color::WHITE);
        resvg::render(&tree, tiny_skia::Transform::from_scale(scale, scale).post_translate(0.0, -(y as f32)), &mut strip.as_mut());
        let rgb: Vec<u8> = strip.data().chunks_exact(4).flat_map(|p| [p[0], p[1], p[2]]).collect();
        rows.write_all(&rgb).map_err(|e| e.to_string())?;
    }
    rows.finish().map_err(|e| e.to_string())
}

/// Write `<name>.svg`, its fonts in a folder `<name> fonts` (install them before opening the SVG in
/// another program), and `<name>.png` when `long_side` asks for one. A map on paper also becomes a
/// `<name>.pdf`, and if it is larger than A4 a `<name> on A4 sheets.pdf`. Returns the files.
pub fn export(world: &World, plan: &MapPlan, long_side: Option<u32>, dir: &Path, name: &str) -> Result<Vec<PathBuf>, String> {
    write(&svg(world, plan)?, plan, long_side, dir, name)
}

/// [`export`] for a map that is already drawn (`text`, from [`svg`]).
pub fn write(text: &str, plan: &MapPlan, long_side: Option<u32>, dir: &Path, name: &str) -> Result<Vec<PathBuf>, String> {
    let folder = dir.join(format!("{name} fonts"));
    std::fs::create_dir_all(&folder).map_err(|e| format!("can't create {}: {e}", folder.display()))?;
    let put = |path: PathBuf, bytes: &[u8]| std::fs::write(&path, bytes).map(|()| path.clone()).map_err(|e| format!("can't write {}: {e}", path.display()));
    let mut out = vec![put(dir.join(format!("{name}.svg")), text.as_bytes())?];
    if let Some(long_side) = long_side {
        let mut bytes = Vec::new();
        png(text, long_side, &mut bytes)?;
        out.push(put(dir.join(format!("{name}.png")), &bytes)?);
    }
    if !matches!(plan.paper, Paper::Pixels { .. }) {
        let pdf = pdf::Pdf::new(text, &plan.title, plan.paper, plan.upright)?;
        out.push(put(dir.join(format!("{name}.pdf")), &pdf.whole()?)?);
        if let Some(sheets) = pdf.sheets()? {
            out.push(put(dir.join(format!("{name} on A4 sheets.pdf")), &sheets)?);
        }
    }
    let l = &plan.look.letters;
    let families: Vec<String> = [&l.title, &l.state, &l.sea, &l.water, &l.mountains, &l.town, &l.seat, &l.small].map(|l| l.font.family.clone()).to_vec();
    for (file, bytes) in fonts::files_of(&families) {
        out.push(put(folder.join(file), bytes)?);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::peopled_world;

    #[test]
    fn every_look_makes_a_map() {
        let w = peopled_world();
        let town = w.alive.as_ref().unwrap().society.settlements[0].dir;
        let middle_deg = crate::alive::gazetteer::degrees(town).into();
        for look in Look::built_in() {
            let plan = MapPlan::new("A & B", Extent::Region { middle_deg, width_km: 2500.0 }, look);
            let text = svg(&w, &plan).unwrap();
            for part in ["id=\"Sea\"", "id=\"Towns\"", "id=\"State_names\"", "id=\"Frame\"", "A &amp; B"] {
                assert!(text.contains(part), "{part} in {}", plan.look.name);
            }
            // Not in the pictures inside it, whose letters mean nothing.
            let words: String = text.split("base64,").enumerate().map(|(k, part)| if k == 0 { part } else { part.split_once('"').map_or("", |p| p.1) }).collect();
            assert!(!words.contains("NaN") && !words.contains("inf"));
            assert!(!text.contains("linecap=\"miter\""), "no such line end");
            assert_eq!(text, svg(&w, &plan).unwrap(), "the same again");
            let mut file = Vec::new();
            png(&text, 400, &mut file).unwrap();
            assert!(file.len() > 20_000);
        }
        let mut hexes = MapPlan::new("Hexes", Extent::Region { middle_deg, width_km: 600.0 }, Look::ink());
        hexes.grid = Some(crate::grid::Grid::fitting(crate::grid::Cells::HexFlat, 600.0));
        let text = svg(&w, &hexes).unwrap();
        assert!(text.contains("id=\"Grid_numbers\"") && text.contains("1 hex = 20 km"));
        let world = MapPlan::new("World", Extent::World, Look::atlas());
        assert!(svg(&w, &world).unwrap().contains("id=\"Relief\""));
    }
}
