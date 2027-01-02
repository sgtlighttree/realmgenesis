//! Finished maps: a part of the world in a chosen look, with symbols, names, title, frame, scale and
//! legend, as SVG, PDF or PNG (`docs/design/map-looks.md`).

pub mod by_hand;
mod draw;
pub mod fonts;
pub mod live;
pub mod look;
mod marks;
mod more;
mod names;
mod out;
pub mod own;
pub mod page;
pub mod pdf;
mod pen;
mod place;
mod sheet;
pub mod stamps;
pub(crate) mod survey;
pub mod symbols;
mod trace;

pub use by_hand::{ByHand, Sheet};
pub use draw::{Ground, Layout};
pub use look::{Lettering, Line, Look};
pub use own::OwnLook;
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
    /// What the author changed about the names.
    #[serde(default)]
    pub names: ByHand,
}

impl MapPlan {
    pub fn new(title: &str, extent: Extent, look: Look) -> Self {
        Self { title: title.into(), subtitle: String::new(), extent, projection: MapProjection::default(), paper: Paper::A3, upright: false, look, compass: true, scale: true, legend: true, grid: None, names: ByHand::default() }
    }
}

/// A finished map that stays with its world: its plan, from which it is drawn again.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct KeptMap {
    pub id: u32,
    /// The world it shows. The names on it mean nothing in another one.
    pub seed: u64,
    pub plan: MapPlan,
}

impl KeptMap {
    /// Could this be drawn? A damaged file may hold anything.
    pub fn is_sound(&self) -> bool {
        let paper = match self.plan.paper {
            Paper::Pixels { width, height } => [width, height].iter().all(|v| (16..=16384).contains(v)),
            _ => true,
        };
        let place = |p: [f64; 2]| p[0].abs() <= 90.0 && p[1].abs() <= 360.0;
        let extent = match self.plan.extent {
            Extent::World => true,
            Extent::Region { middle_deg, width_km } => place(middle_deg) && width_km > 0.0 && width_km < 1e6,
        };
        paper && extent && place(self.plan.projection.middle_deg) && self.plan.look.is_sound()
    }
}

/// The map as an SVG document.
pub fn svg(world: &World, plan: &MapPlan) -> Result<String, String> {
    Ok(sheet(world, plan)?.svg)
}

/// The map with its names, to change them.
pub fn sheet(world: &World, plan: &MapPlan) -> Result<Sheet, String> {
    let ground = Ground::new(world, plan)?;
    draw::draw(world, &ground, &Layout::new(world, &ground, plan), plan)
}

/// [`sheet`] for another look on the same ground, much faster. The layout must fit the plan.
pub fn sheet_on(world: &World, ground: &Ground, layout: &Layout, plan: &MapPlan) -> Result<Sheet, String> {
    draw::draw(world, ground, layout, plan)
}

/// A picture: its width, and 4 bytes a pixel, colours not multiplied with how opaque they are.
pub struct Rgba {
    pub width: u32,
    pub pixels: Vec<u8>,
}

fn tree_of(svg: &str) -> Result<usvg::Tree, String> {
    let options = usvg::Options { fontdb: fonts::database(), font_family: fonts::ALEGREYA_SANS.into(), ..Default::default() };
    usvg::Tree::from_str(svg, &options).map_err(|e| format!("can't draw the map: {e}"))
}

fn draw_tree(tree: &usvg::Tree, scale: f32) -> Result<Rgba, String> {
    let [w, h] = [tree.size().width(), tree.size().height()].map(|v| ((v * scale).ceil() as u32).clamp(1, MAX_PIXELS));
    let mut map = tiny_skia::Pixmap::new(w, h).ok_or("a picture needs a size")?;
    resvg::render(tree, tiny_skia::Transform::from_scale(scale, scale), &mut map.as_mut());
    let pixels = map.pixels().iter().map(|p| p.demultiply()).flat_map(|c| [c.red(), c.green(), c.blue(), c.alpha()]).collect();
    Ok(Rgba { width: w, pixels })
}

/// The largest picture, pixels along the longer side.
pub const MAX_PIXELS: u32 = 16384;

/// Draw an SVG from [`svg`] as a PNG, `long_side` pixels along its longer side. It is drawn in
/// strips, so that a very large one doesn't need the memory for all of it at once.
pub fn png(svg: &str, long_side: u32, out: impl Write) -> Result<(), String> {
    if !(16..=MAX_PIXELS).contains(&long_side) {
        return Err(format!("a picture can be 16 to {MAX_PIXELS} pixels long, not {long_side}"));
    }
    let tree = tree_of(svg)?;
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
    let families: Vec<String> = [&l.title, &l.state, &l.province, &l.sea, &l.water, &l.mountains, &l.town, &l.seat, &l.landmark, &l.small].map(|l| l.font.family.clone()).to_vec();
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
    fn own_drawings_are_on_the_map() {
        let w = peopled_world();
        let town = w.alive.as_ref().unwrap().society.settlements[0].dir;
        let middle_deg = crate::alive::gazetteer::degrees(town).into();
        let stamp: stamps::Stamp = serde_json::from_str(r##"{"name":"Red","svg":"<svg xmlns='http://www.w3.org/2000/svg' width='9' height='9'><defs><linearGradient id='a'><stop stop-color='#f00000'/><stop offset='1' stop-color='#ff0000'/></linearGradient></defs><rect width='9' height='9' fill='url(#a)'/></svg>"}"##).unwrap();
        let mut look = Look::parchment();
        for kind in symbols::Kind::ALL {
            look.symbols_to_draw().stamps_mut(kind).push(stamp.clone());
        }
        let plan = MapPlan::new("Own", Extent::Region { middle_deg, width_km: 2500.0 }, look);
        let text = svg(&w, &plan).unwrap();
        assert!(text.matches("<use ").count() > 20 && text.matches(&format!("<g id=\"{}\"", stamp.id())).count() == 1);
        let mut file = Vec::new();
        png(&text, 700, &mut file).unwrap();
        let mut r = png::Decoder::new(std::io::Cursor::new(&file)).read_info().unwrap();
        let mut rgb = vec![0; r.output_buffer_size().unwrap()];
        r.next_frame(&mut rgb).unwrap();
        assert!(rgb.chunks_exact(3).filter(|c| c[0] > 200 && c[1] < 40 && c[2] < 40).count() > 200, "they can't be seen");
        assert!(pdf::Pdf::new(&text, "Own", plan.paper, plan.upright).unwrap().whole().unwrap().starts_with(b"%PDF"));
        // It is part of the look, and stays the same in a file.
        let own = OwnLook::copy_of(&plan.look, &[]);
        assert_eq!(OwnLook::from_text(&own.to_text()).unwrap(), own);
    }

    #[test]
    fn every_look_makes_a_map() {
        let w = peopled_world();
        let town = w.alive.as_ref().unwrap().society.settlements[0].dir;
        let middle_deg = crate::alive::gazetteer::degrees(town).into();
        for look in Look::built_in() {
            let plan = MapPlan::new("A &\u{b} B", Extent::Region { middle_deg, width_km: 2500.0 }, look);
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
        // The live view's symbols stand on dry land, and stay when the view moves.
        let style = Look::parchment().symbols.unwrap();
        let area = live::Area { centre: town, reach: 0.25, level: live::level_for(4.0) };
        let there = live::place(&w, &style, area);
        assert!(there.len() > 100, "{} symbols", there.len());
        assert!(there.iter().all(|p| p.height_m > 0.0));
        let beside = glam::DQuat::from_axis_angle(town.any_orthonormal_vector(), 0.05) * town;
        let then: std::collections::HashSet<_> = live::place(&w, &style, live::Area { centre: beside, ..area }).iter().map(|p| p.dir.to_array().map(f64::to_bits)).collect();
        let inside: Vec<_> = there.iter().filter(|p| p.dir.angle_between(town) < 0.18).collect();
        let kept = inside.iter().filter(|p| then.contains(&p.dir.to_array().map(f64::to_bits))).count();
        assert!(kept as f64 > 0.99 * inside.len() as f64, "{kept} of {} are still there", inside.len());
        // Other colors on the same ground and layout are the same map as one drawn from the beginning.
        let plan = MapPlan::new("Mine", Extent::Region { middle_deg, width_km: 2500.0 }, Look::parchment());
        let ground = Ground::new(&w, &plan).unwrap();
        let layout = Layout::new(&w, &ground, &plan);
        let mut look = plan.look.with_color(own::Part::Ink, [20, 30, 90]).with_color(own::Part::Sea, [120, 160, 200]);
        (look.name, look.frame, look.age) = ("Blue".into(), look::FrameStyle::Degrees, 0.0);
        look.set_height_colors(true);
        own::Stroke::Full.put_on(&mut look.state_border);
        let mine = MapPlan { look, ..plan.clone() };
        assert!(layout.fits(&mine));
        assert_eq!(sheet_on(&w, &ground, &layout, &mine).unwrap().svg, svg(&w, &mine).unwrap());
        // Letters and drawings need another layout.
        let mut look = Look::atlas();
        look.symbols_to_draw().heights = true;
        look.towns = look::Towns::Drawn;
        look.names_size = 0.8;
        let mine = MapPlan { look, ..plan.clone() };
        assert!(!layout.fits(&mine));
        assert!(svg(&w, &mine).unwrap().contains("id=\"Mountains_and_hills\""));
        // Names by hand: the capital's name moves and turns, another town's goes, and there is a new text.
        let mut plan = MapPlan::new("By hand", Extent::Region { middle_deg, width_km: 2500.0 }, Look::parchment());
        let auto = sheet(&w, &plan).unwrap();
        let towns: Vec<_> = auto.names(&ByHand::default()).into_iter().filter(|n| matches!(n.id, by_hand::NameId::Town(_))).collect();
        assert!(!auto.bare().contains("<textPath") && towns.len() > 1);
        let to = towns[0].middle.lerp(auto.page.size * 0.5, 0.4);
        plan.names.set(towns[0].id, by_hand::Change { at_deg: auto.degrees(to), turn_and_bend_deg: Some([20.0, 40.0]), size: Some(1.5), hidden: false });
        plan.names.set(towns[1].id, by_hand::Change { hidden: true, ..Default::default() });
        let own = plan.names.write("Here be dragons", by_hand::Style::Sea, auto.degrees(auto.page.size * 0.5).unwrap()).unwrap();
        let changed = sheet(&w, &plan).unwrap();
        for s in [&auto, &changed] {
            let n = s.name_of(towns[0].id, &plan.names).unwrap();
            assert!(n.middle.distance(to) < 0.6, "{} and {to}", n.middle);
            assert!((n.turn_and_bend_deg[0] - 20.0).abs() < 0.5 && (n.turn_and_bend_deg[1] - 40.0).abs() < 9.0, "{:?}", n.turn_and_bend_deg);
            assert!(n.meets(n.middle, 1.0) && !n.meets(n.middle + 200.0, 1.0));
            let picture = n.picture(2.0).unwrap();
            assert!(picture.pixels.chunks(4).any(|p| p[3] > 200) && picture.pixels[3] == 0);
            assert!(s.name_of(towns[1].id, &plan.names).is_none() && s.name_of(own, &plan.names).is_some());
        }
        // Names nobody touched stay where they were.
        let (a, b) = (auto.names(&ByHand::default()), changed.names(&plan.names));
        let same = |n: &&by_hand::Name| b.iter().any(|m| m.id == n.id && m.middle == n.middle);
        assert_eq!((a.iter().filter(same).count(), b.len()), (a.len() - 2, a.len()));
        assert!(changed.svg.contains("HERE BE DRAGONS") || changed.svg.contains("Here be dragons"));

        let mut hexes = MapPlan::new("Hexes", Extent::Region { middle_deg, width_km: 600.0 }, Look::ink());
        hexes.grid = Some(crate::grid::Grid::fitting(crate::grid::Cells::HexFlat, 600.0));
        let text = svg(&w, &hexes).unwrap();
        assert!(text.contains("id=\"Grid_numbers\"") && text.contains("1 hex = 20 km"));
        let world = MapPlan::new("World", Extent::World, Look::atlas());
        assert!(svg(&w, &world).unwrap().contains("id=\"Relief\""));
    }
}
